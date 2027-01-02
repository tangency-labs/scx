// Written for solidcorex. Apache-2.0.
//! A blend at the foot of a step longer than the plate it stands on ends at the plate's end face, on
//! planes and on their nets alike (row `PF13148`). The overhang's underside carries the plate's top on,
//! facing the other way. Cut by it as well, the fill ran on under the overhang to the step's far end.
//!
//! The plate is 30 long, z -10 to 0, the step 12 deep and 8 high with its wall's foot at y = 14. A fill
//! gains its section times the plate's length over it: with an end that leans, the integral of that
//! length over the section, the end carried on. The volumes are by hand.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EndStyle, InsertError, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    block, chamfer_ask, cut, cylinder, edge_at, extrude_on, frame, full_clean, g2_ask, p3,
    plane_xy, plane_xz, polygon, round_ask, union, vol,
};

/// The part: how far the step runs past the plate at both ends, and what leans.
#[derive(Debug, Clone, Copy, Default)]
struct Part {
    /// Past the plate's end at x = 0, and past the one at x = 30.
    past: [f64; 2],
    /// How far the wall's top stands back from its foot.
    wall: f64,
    /// How far the plate's end at x = 30 runs on over 14 of y, through the step's foot.
    skew: f64,
    /// How far that end stands out at the plate's bottom.
    under: f64,
}

impl Part {
    fn body(self) -> Brep {
        let Self {
            past: [a, b],
            wall,
            skew,
            under,
        } = self;
        let plate = if under == 0.0 {
            let far = 30.0 + skew * 12.0 / 14.0;
            let plan = [[0.0, 0.0], [30.0 - skew, 0.0], [far, 26.0], [0.0, 26.0]];
            extrude_on(&plane_xy(), polygon(&plan), vec![], -10.0, 0.0)
        } else {
            let side = [[0.0, -10.0], [30.0 + under, -10.0], [30.0, 0.0], [0.0, 0.0]];
            extrude_on(&plane_xz(), polygon(&side), vec![], -26.0, 0.0)
        };
        let across = frame(Point3::ORIGIN, Vec3::X, Vec3::Y);
        let section = [[14.0, 0.0], [26.0, 0.0], [26.0, 8.0], [14.0 + wall, 8.0]];
        let step = extrude_on(&across, polygon(&section), vec![], -a, 30.0 + b);
        union(&plate, &step)
    }

    /// What a chamfer of 3 at the foot gains.
    fn chamfer(self) -> f64 {
        let up = fmath::hypot(self.wall, 8.0);
        let (y, z) = (3.0 * self.wall / up, 3.0 * 8.0 / up);
        let area = 0.5 * 3.0 * z;
        area * (30.0 + self.skew / 14.0 * (y - 3.0) / 3.0 - self.under / 10.0 * z / 3.0)
    }

    /// What a round of 3 gains at an upright wall.
    fn round(self) -> f64 {
        // the section's area, and its centroid's distance from either side
        let area = 9.0 * (1.0 - PI / 4.0);
        let off = 3.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        area * (30.0 - (self.skew / 14.0 + self.under / 10.0) * off)
    }
}

const FOOT: [f64; 3] = [10.0, 14.0, 0.0];

fn blended(b: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|m| m.done.body)
}

/// The blend `ask` makes on the planes and on their nets, in both modes: `gain` more, Full clean.
fn gains(what: &str, b: &Brep, ask: impl Fn(&Brep) -> BlendAsk, gain: f64) {
    let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    for (kind, b) in [("planes", b), ("nets", &nets)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{what}, {kind}, {proofs:?}");
            let done = blended(b, ask(b), proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            let off = vol(&done) - vol(b) - gain;
            assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
            full_clean(&done, &what);
        }
    }
}

fn foot(b: &Brep) -> Vec<scx_brep::EdgeId> {
    vec![edge_at(b, p3(FOOT[0], FOOT[1], FOOT[2]))]
}

/// The step longer at the one end, the other and both.
#[test]
fn a_blend_at_a_foot_stops_at_the_plates_end() {
    for past in [[0.0, 3.0], [3.0, 0.0], [3.0, 5.0], [0.0, 0.02]] {
        let part = Part {
            past,
            ..Part::default()
        };
        let (b, what) = (part.body(), format!("{past:?}"));
        gains(&what, &b, |b| chamfer_ask(foot(b), 3.0), part.chamfer());
        gains(&what, &b, |b| round_ask(foot(b), 3.0), part.round());
    }
}

/// A wall and a plate's end that lean, both ways: the end's plane carried on closes the fill.
#[test]
fn a_leaning_wall_and_a_leaning_end_close_alike() {
    let past = [0.0, 3.0];
    let some = |wall, skew, under| Part {
        past,
        wall,
        skew,
        under,
    };
    for s in [-1.0, 1.0] {
        for part in [
            some(2.0 * s, 0.0, 0.0),
            some(0.0, 3.0 * s, 0.0),
            some(0.0, 0.0, 3.0 * s),
        ] {
            let b = part.body();
            let what = format!("{part:?}");
            gains(&what, &b, |b| chamfer_ask(foot(b), 3.0), part.chamfer());
            if part.wall == 0.0 {
                gains(&what, &b, |b| round_ask(foot(b), 3.0), part.round());
            }
        }
    }
}

/// An underside that sinks from the plate's end, by less than 10 degrees and by more, and one that
/// rises by less: the fill stops at the end and nothing hangs below the plate's top. The cut in the
/// cavity such a part leaves stops there too.
#[test]
fn a_sloping_underside_leaves_the_end_alone() {
    let part = Part {
        past: [0.0, 3.0],
        ..Part::default()
    };
    for drop in [0.3, 2.0, 6.0] {
        let wedge = polygon(&[[30.0, 0.0], [33.0, -drop], [33.0, 0.0]]);
        let b = union(
            &part.body(),
            &extrude_on(&plane_xz(), wedge, vec![], -26.0, -14.0),
        );
        let what = format!("{drop} down");
        gains(&what, &b, |b| chamfer_ask(foot(b), 3.0), part.chamfer());
        gains(&what, &b, |b| round_ask(foot(b), 3.0), part.round());
        let b = cavity(&b);
        let what = format!("{what}, its cavity");
        gains(&what, &b, |b| chamfer_ask(foot(b), 3.0), -part.chamfer());
        gains(&what, &b, |b| round_ask(foot(b), 3.0), -part.round());
    }
    let wedge = polygon(&[[30.0, 0.0], [34.0, 0.0], [34.0, 0.4]]);
    let b = cut(
        &part.body(),
        &extrude_on(&plane_xz(), wedge, vec![], -27.0, -13.0),
    );
    gains("up", &b, |b| chamfer_ask(foot(b), 3.0), part.chamfer());
}

/// The cavity `part` leaves in a block.
fn cavity(part: &Brep) -> Brep {
    let around = polygon(&[[-5.0, -5.0], [50.0, -5.0], [50.0, 35.0], [-5.0, 35.0]]);
    cut(&extrude_on(&plane_xy(), around, vec![], -15.0, 15.0), part)
}

/// The same edge of the cavity the part leaves in a block, convex there: what the fill added is cut.
#[test]
fn the_same_edge_of_a_cavity_stops_there_too() {
    let part = Part {
        past: [0.0, 3.0],
        ..Part::default()
    };
    let b = cavity(&part.body());
    gains("cavity", &b, |b| chamfer_ask(foot(b), 3.0), -part.chamfer());
}

/// A rib 2 wide whose end slopes 6 up over `run` out over its block's front: within 10 degrees of the
/// block's top the slope's chamfer ends on the front, on planes and on nets, along either axis. The
/// nets of the rib along y ran on to the block's top.
#[test]
fn a_flat_slope_out_over_a_front_ends_on_the_front() {
    for (out, side) in [(Vec3::X, Vec3::Y), (Vec3::Y, -Vec3::X)] {
        let across = frame(Point3::ORIGIN, -side, out);
        for run in [40.0, 60.0] {
            let block = polygon(&[[-20.0, -5.0], [0.0, -5.0], [0.0, 0.0], [-20.0, 0.0]]);
            let rib = polygon(&[[0.0, 0.0], [run, 6.0], [-15.0, 6.0], [-15.0, 0.0]]);
            let b = union(
                &extrude_on(&across, block, vec![], -10.0, 10.0),
                &extrude_on(&across, rib, vec![], -1.0, 1.0),
            );
            let on = Point3::ORIGIN + out * (0.5 * run) + side + Vec3::Z * 3.0;
            // the section's centroid stands 0.3 off the slope, and the chamfer is shorter there by
            // the slope's rise at the front and by its run at the top
            let short = 0.3 * (6.0 / run + run / 6.0);
            let gain = -0.5 * 0.9 * 0.9 * (fmath::hypot(run, 6.0) - short);
            let what = format!("{out:?}, over {run}");
            gains(&what, &b, |b| chamfer_ask(vec![edge_at(b, on)], 0.9), gain);
        }
    }
}

/// A block 20 x 20 x 5 with its front at x = 0 and its top at z = 0, and on it the rib 2 wide whose end
/// slopes 6 up over `run` out over that front, in the frame `at`. Each face's ring starts `start`
/// corners on, which turns the axes the face, and so its net, is written in.
fn sloping_rib(run: f64, at: &Frame, start: usize) -> Brep {
    let points = [
        [-20.0, -10.0, -5.0],
        [0.0, -10.0, -5.0],
        [0.0, 10.0, -5.0],
        [-20.0, 10.0, -5.0],
        [-20.0, -10.0, 0.0],
        [0.0, -10.0, 0.0],
        [0.0, 10.0, 0.0],
        [-20.0, 10.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 1.0, 0.0],
        [-15.0, 1.0, 0.0],
        [-15.0, -1.0, 0.0],
        [run, -1.0, 6.0],
        [run, 1.0, 6.0],
        [-15.0, 1.0, 6.0],
        [-15.0, -1.0, 6.0],
    ]
    .map(|[x, y, z]| at.to_world(Point3::new(x, y, z)));
    let rings: [&[usize]; 11] = [
        &[0, 3, 2, 1],
        &[0, 1, 5, 4],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
        &[1, 2, 6, 9, 8, 5],
        &[4, 5, 8, 11, 10, 9, 6, 7],
        &[8, 9, 13, 12],
        &[12, 13, 14, 15],
        &[10, 11, 15, 14],
        &[8, 12, 15, 11],
        &[9, 10, 14, 13],
    ];
    let rings = rings.map(|ring| {
        let mut ring = ring.to_vec();
        let n = ring.len();
        ring.rotate_left(start % n);
        ring
    });
    let doc = Document::default();
    scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The rib's slope blended on its edge at y = 1: from over 10 degrees on the blend goes on down to the
/// block's top, whichever way the part lies and its faces are written, on planes and on nets. Its
/// section `area` runs the slope's whole length: what the top end takes off it the foot gives back.
///
/// Under 18.4 degrees the rail on the rib's side meets the block's top more than three sizes past the
/// edge's end, and the blend ended on the block's front carried up, but on a net with rounding in it.
#[test]
fn a_slope_over_ten_degrees_ends_on_the_blocks_top() {
    let (s, c) = (fmath::sin(0.65), fmath::cos(0.65));
    let lies = [
        (Vec3::Z, Vec3::X),
        (Vec3::Z, Vec3::Y),
        (Vec3::X, Vec3::Z),
        (Vec3::Z, Vec3::new(c, s, 0.0)),
        (Vec3::new(0.0, -s, c), Vec3::new(c, s * s, s * c)),
    ];
    let chamfer: fn(Vec<scx_brep::EdgeId>, f64) -> BlendAsk = chamfer_ask;
    for (i, (z, x)) in lies.into_iter().enumerate() {
        let x = x - z * x.dot(z);
        let at = frame(Point3::ORIGIN, z, x);
        for (j, run) in [34.02, 28.0, 20.0, 18.0, 6.0].into_iter().enumerate() {
            let b = sloping_rib(run, &at, i + j);
            let on = at.to_world(Point3::new(0.5 * run, 1.0, 3.0));
            let long = fmath::hypot(run, 6.0);
            let asks = [
                ("chamfer", chamfer, 0.5 * 0.9 * 0.9),
                ("round", round_ask, (1.0 - PI / 4.0) * 0.9 * 0.9),
            ];
            for (kind, ask, area) in asks {
                let what = format!("{kind}, lying {i}, over {run}");
                gains(&what, &b, |b| ask(vec![edge_at(b, on)], 0.9), -area * long);
            }
        }
    }
}

/// [`sloping_rib`] on a block whose front stands `back` behind the slope's foot: the rib's underside
/// carries the block's top on there, facing the other way.
fn rib_over_the_front(run: f64, back: f64, at: &Frame, start: usize) -> Brep {
    let points = [
        [-20.0, -10.0, -5.0],
        [-back, -10.0, -5.0],
        [-back, 10.0, -5.0],
        [-20.0, 10.0, -5.0],
        [-20.0, -10.0, 0.0],
        [-back, -10.0, 0.0],
        [-back, 10.0, 0.0],
        [-20.0, 10.0, 0.0],
        [-back, -1.0, 0.0],
        [-back, 1.0, 0.0],
        [-15.0, 1.0, 0.0],
        [-15.0, -1.0, 0.0],
        [run, -1.0, 6.0],
        [run, 1.0, 6.0],
        [-15.0, 1.0, 6.0],
        [-15.0, -1.0, 6.0],
        [0.0, -1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]
    .map(|[x, y, z]| at.to_world(Point3::new(x, y, z)));
    let rings: [&[usize]; 12] = [
        &[0, 3, 2, 1],
        &[0, 1, 5, 4],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
        &[1, 2, 6, 9, 8, 5],
        &[4, 5, 8, 11, 10, 9, 6, 7],
        &[8, 9, 17, 16],
        &[16, 17, 13, 12],
        &[12, 13, 14, 15],
        &[10, 11, 15, 14],
        &[8, 16, 12, 15, 11],
        &[9, 10, 14, 13, 17],
    ];
    let rings = rings.map(|ring| {
        let mut ring = ring.to_vec();
        let n = ring.len();
        ring.rotate_left(start % n);
        ring
    });
    let doc = Document::default();
    scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Row `PF13414`: where the block stops short of the slope's foot the blend ends level with the block's
/// top all the same, on planes and on their nets, whether nets are read as the planes they are or not.
/// On planes a chamfer ran on along the slope's line and cut a groove down through the block; nets were
/// refused. The section runs the slope's whole length, as in [`a_slope_over_ten_degrees_ends_on_the_blocks_top`].
#[test]
fn a_slope_past_the_front_ends_level_with_the_blocks_top() {
    let (s, c) = (fmath::sin(0.65), fmath::cos(0.65));
    let lies = [
        (Vec3::Z, Vec3::X),
        (Vec3::new(0.0, -s, c), Vec3::new(c, s * s, s * c)),
    ];
    let styles = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];
    // the issue's set-back and size on every slope, and one of these beside it
    let others = [(2.0, 0.9), (0.1, 0.9), (0.5, 0.3)];
    let mut turn = 0;
    for (lie, (z, x)) in lies.into_iter().enumerate() {
        let at = frame(Point3::ORIGIN, z, x - z * x.dot(z));
        for (slope, degrees) in [10.01, 12.0, 20.0, 45.0].into_iter().enumerate() {
            let run = 6.0 / fmath::tan(f64::to_radians(degrees));
            let on = at.to_world(Point3::new(0.5 * run, 1.0, 3.0));
            for (back, size) in [(0.5, 0.9), others[(slope + lie) % 3]] {
                let b = rib_over_the_front(run, back, &at, turn);
                let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
                let ends = styles[turn % 3];
                turn += 1;
                for (round, area) in [(false, 0.5), (true, 1.0 - PI / 4.0)] {
                    let gain = -area * size * size * fmath::hypot(run, 6.0);
                    for (b, read) in [(&b, true), (&nets, true), (&nets, false)] {
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let what = format!(
                                "{degrees} degrees, {back} back, size {size}, round {round}, {ends:?}, \
                                 nets {}, read {read}, {proofs:?}",
                                core::ptr::eq(b, &raw const nets)
                            );
                            let edge = vec![edge_at(b, on)];
                            let ask = if round {
                                round_ask(edge, size)
                            } else {
                                chamfer_ask(edge, size)
                            };
                            let opts = BlendOptions {
                                ends,
                                ..BlendOptions::default()
                            };
                            let settings = Settings::new()
                                .with_proofs(proofs)
                                .with_geometry_promotion_disabled(!read);
                            let (doc, mut scratch, stop) =
                                (Document::default(), Scratch::new(), Stop::new());
                            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                            let made = blend_with(b, &[ask], &opts, &mut cx)
                                .unwrap_or_else(|e| panic!("{what}: {e}"))
                                .done
                                .body;
                            let off = vol(&made) - vol(b) - gain;
                            assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
                            full_clean(&made, &what);
                        }
                    }
                }
            }
        }
    }
}

/// Both edges of the slope at once on the tilted part, .2 left of the rib's width between them: as far
/// apart as where the part stands upright.
#[test]
fn both_edges_of_a_tilted_slope_past_the_front() {
    let (s, c) = (fmath::sin(0.45), fmath::cos(0.45));
    let at = frame(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X);
    for degrees in [10.01, 20.0] {
        let run = 6.0 / fmath::tan(f64::to_radians(degrees));
        let b = rib_over_the_front(run, 0.5, &at, 0);
        let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let on = |y: f64| edge_at(&b, at.to_world(Point3::new(0.5 * run, y, 3.0)));
        for (round, area) in [(false, 0.5), (true, 1.0 - PI / 4.0)] {
            let edges = vec![on(1.0), on(-1.0)];
            let ask = if round {
                round_ask(edges, 0.9)
            } else {
                chamfer_ask(edges, 0.9)
            };
            let settings = Settings::new().with_geometry_promotion_disabled(true);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("{degrees} degrees, round {round}");
            let made = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
            let off = vol(&made) - vol(&b) + 2.0 * area * 0.81 * fmath::hypot(run, 6.0);
            assert!(off.abs() < 1e-5, "{what}: off by {off:e}");
            full_clean(&made, &what);
        }
    }
}

/// Nets left as nets: a grant too small for that blend ends it as `Exhausted`, never as another refusal
/// or another body, and a stop as `Cancelled`.
#[test]
fn past_the_front_on_nets_the_blend_is_paid_for() {
    let b = rib_over_the_front(28.0, 0.5, &Frame::WORLD, 0);
    let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let gain = -0.5 * 0.9 * 0.9 * fmath::hypot(28.0, 6.0);
    let edge = edge_at(&b, Point3::new(14.0, 1.0, 3.0));
    let doc = Document::default();
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = limit
            .map_or_else(Settings::new, |l| Settings::new().with_budget(l))
            .with_geometry_promotion_disabled(true);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let ask = [chamfer_ask(vec![edge], 0.9)];
        blend_with(&b, &ask, &BlendOptions::default(), &mut cx)
            .map(|m| (vol(&m.done.body) - vol(&b), m.done.report.work))
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let (_, work) = run(None, &go).unwrap();
    let limits = std::iter::successors(Some(0_u64), |l| Some(l + 1 + l / 6));
    let mut short = 0;
    for limit in limits.take_while(|&l| l < work).chain([work]) {
        match run(Some(limit), &go) {
            Ok((gained, _)) => assert!((gained - gain).abs() < 1e-5, "{limit}: {gained}"),
            Err(e) => {
                assert_eq!(e, ErrorKind::Exhausted, "{limit}");
                short += 1;
            }
        }
    }
    assert!(short > 0);
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(None, &stop), Err(ErrorKind::Cancelled));
}

/// Both edges of the slope, and the same rib as a hollow, on nets whose axes are turned.
#[test]
fn both_edges_of_a_slope_and_a_hollow_end_on_the_blocks_top() {
    let at = frame(Point3::ORIGIN, Vec3::Z, Vec3::Y);
    let run = 28.0;
    let gain = -0.5 * 0.9 * 0.9 * fmath::hypot(run, 6.0);
    let on = |y: f64| at.to_world(Point3::new(0.5 * run, y, 3.0));
    for start in 0..4 {
        let b = sloping_rib(run, &at, start);
        let both = |b: &Brep| chamfer_ask(vec![edge_at(b, on(1.0)), edge_at(b, on(-1.0))], 0.9);
        gains(&format!("both, {start}"), &b, both, 2.0 * gain);
        let hollow = cut(&block([-30.0, -40.0, -20.0], [30.0, 50.0, 20.0]), &b);
        let one = |b: &Brep| chamfer_ask(vec![edge_at(b, on(1.0))], 0.9);
        gains(&format!("hollow, {start}"), &hollow, one, -gain);
    }
}

/// On either side of 10 degrees: up to it the slope counts as the block's top carried on, and the blend
/// ends on the front; past it, on the top. The end style asked changes neither.
#[test]
fn the_ten_degrees_part_the_two_ends() {
    let at = frame(Point3::ORIGIN, Vec3::Z, Vec3::Y);
    for (degrees, top) in [(9.99, false), (10.01, true), (17.0, true)] {
        let run = 6.0 / fmath::tan(f64::to_radians(degrees));
        let b = sloping_rib(run, &at, 0);
        let short = if top {
            0.0
        } else {
            0.3 * (6.0 / run + run / 6.0)
        };
        let gain = -0.5 * 0.9 * 0.9 * (fmath::hypot(run, 6.0) - short);
        let on = at.to_world(Point3::new(0.5 * run, 1.0, 3.0));
        for ends in [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn] {
            let opts = BlendOptions {
                ends,
                ..BlendOptions::default()
            };
            let ask = chamfer_ask(vec![edge_at(&b, on)], 0.9);
            let settings = Settings::new();
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(&b, &[ask], &opts, &mut cx).unwrap().done.body;
            let off = vol(&made) - vol(&b) - gain;
            assert!(off.abs() < 1e-5, "{degrees}, {ends:?}: off by {off:e}");
        }
    }
}

/// At 10 degrees itself the blend ends on the front, and a hair past it on the top, wherever the part
/// stands and however it is turned: the last bits of the directions do not choose.
#[test]
fn just_ten_degrees_ends_on_the_front_wherever_the_part_stands() {
    let (s, c) = (fmath::sin(0.65), fmath::cos(0.65));
    let lies = [
        (Vec3::Z, Vec3::X),
        (Vec3::Z, Vec3::new(c, s, 0.0)),
        (Vec3::new(0.0, -s, c), Vec3::X),
    ];
    let angles = [
        (9.999_99, false),
        (10.0, false),
        (10.000_01, true),
        (10.001, true),
    ];
    for (degrees, top) in angles {
        let run = 6.0 / fmath::tan(f64::to_radians(degrees));
        let short = if top {
            0.0
        } else {
            0.3 * (6.0 / run + run / 6.0)
        };
        let gain = -0.5 * 0.9 * 0.9 * (fmath::hypot(run, 6.0) - short);
        for x in [0.0, 1000.0] {
            for (i, (up, along)) in lies.into_iter().enumerate() {
                let at = frame(Point3::new(x, 0.0, 0.0), up, along);
                let b = sloping_rib(run, &at, 0);
                let on = at.to_world(Point3::new(0.5 * run, 1.0, 3.0));
                let what = format!("{degrees} degrees at {x}, lying {i}");
                gains(&what, &b, |b| chamfer_ask(vec![edge_at(b, on)], 0.9), gain);
            }
        }
    }
}

/// A hole through the overhang is no part of the end.
#[test]
fn a_hole_in_the_overhang_changes_nothing() {
    let part = Part {
        past: [0.0, 4.0],
        ..Part::default()
    };
    let b = cut(
        &part.body(),
        &cylinder([32.0, 20.0, -1.0], [0.0, 0.0, 1.0], 0.7, 20.0),
    );
    gains("hole", &b, |b| chamfer_ask(foot(b), 3.0), part.chamfer());
}

/// A curvature-continuous round at the end gains what it does along a plate as long as the step.
#[test]
fn a_smooth_round_ends_there_as_on_a_long_plate() {
    let part = |b| Part {
        past: [0.0, b],
        ..Part::default()
    };
    let level = part(0.0).body();
    let done = blended(&level, g2_ask(foot(&level), 3.0), Proofs::Prove).unwrap();
    let gain = vol(&done) - vol(&level);
    gains("smooth", &part(3.0).body(), |b| g2_ask(foot(b), 3.0), gain);
}

/// The nets' points are paid for: short of the work it takes a blend is `Exhausted`, never another
/// refusal or another body, and a stop is `Cancelled`.
#[test]
fn short_of_its_work_the_blend_is_exhausted() {
    let part = Part {
        past: [0.0, 3.0],
        ..Part::default()
    };
    let b = scx_bodyq::nurbs_twin(&part.body(), &[]).unwrap().body;
    let doc = Document::default();
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let ask = [chamfer_ask(foot(&b), 3.0)];
        blend_with(&b, &ask, &BlendOptions::default(), &mut cx)
            .map(|m| (vol(&m.done.body) - vol(&b), m.done.report.work))
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let (gain, work) = run(None, &go).unwrap();
    assert!((gain - part.chamfer()).abs() < 1e-5, "{gain}");
    let mut built = false;
    let limits = std::iter::successors(Some(0_u64), |l| Some(l + 1 + l / 6));
    for limit in limits.take_while(|&l| l < work).chain([work - 1, work]) {
        match run(Some(limit), &go) {
            Ok((gained, w)) => {
                // the blend's last reading, of what it made, is left out where the grant ends in it
                assert!(
                    w <= work && (gained - gain).abs() < 1e-9,
                    "{limit}: {gained}"
                );
                built = true;
            }
            Err(e) => assert!(!built && e == ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
    }
    assert!(built);
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(None, &stop), Err(ErrorKind::Cancelled));
}
