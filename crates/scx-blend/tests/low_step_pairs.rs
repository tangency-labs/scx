// Written for solidcorex. Apache-2.0.
//! Both long edges of a step lower than their two radii, rounded (row `PF9073`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{arc, block, cut, cylinder, edge_at, extrude_xy, line, mm, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const OVER: [EdgeOverflow; 2] = [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast];

#[derive(Clone, Copy)]
struct Step {
    len: f64,
    wide: f64,
    z0: f64,
    y: f64,
    h: f64,
}

impl Step {
    fn body(&self) -> Brep {
        union(
            &block([0.0; 3], [self.len, self.wide, self.z0]),
            &block(
                [0.0, self.y, self.z0],
                [self.len, self.wide - self.y, self.h],
            ),
        )
    }

    /// The part with the top edge rounded `t` and the foot `f`: the section's sum. `top_first`:
    /// the top's circle touches the riser and the foot's touches the top's, else the other way.
    fn truth(&self, t: f64, f: f64, top_first: bool) -> f64 {
        let up = t + f - self.h;
        let d = if up <= 0.0 {
            t + f
        } else {
            ((t + f) * (t + f) - up * up).sqrt()
        };
        let (ty, fy) = if top_first {
            (self.y + t, self.y + t - d)
        } else {
            (self.y - f + d, self.y - f)
        };
        self.section((t, f), (fy, f), (ty, self.h - t))
    }

    /// The height of the part at `y`, rounded with the top's radius `t` and the foot's `f`: their
    /// middles `foot` and `top` are `t + f` apart, heights from the floor.
    fn at(&self, (t, f): (f64, f64), foot: (f64, f64), top: (f64, f64), y: f64) -> f64 {
        let ((fy, fz), (ty, tz)) = (foot, top);
        let join = fy + (ty - fy) * f / (t + f);
        // the foot's ball ends on the floor under its middle, or on the floor's far edge
        self.z0
            + if y < fy {
                0.0
            } else if y < join {
                fz - (f * f - (y - fy) * (y - fy)).max(0.0).sqrt()
            } else if y < ty {
                tz + (t * t - (ty - y) * (ty - y)).max(0.0).sqrt()
            } else {
                self.h
            }
    }

    /// The volume under [`Step::at`], the section's sum.
    fn section(&self, r: (f64, f64), foot: (f64, f64), top: (f64, f64)) -> f64 {
        let n = 400_000_u32;
        let s = self.wide / f64::from(n);
        let sum: f64 = (0..n)
            .map(|i| self.at(r, foot, top, (f64::from(i) + 0.5) * s))
            .sum();
        sum * s * self.len
    }
}

/// A blended body and what the blend said of it.
type Said = (Brep, Vec<Warning>);

fn round(
    b: &Brep,
    picks: &[(EdgeId, f64)],
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Said, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    round_as(b, picks, edge_overflow, &settings)
}

fn round_as(
    b: &Brep,
    picks: &[(EdgeId, f64)],
    edge_overflow: EdgeOverflow,
    settings: &Settings,
) -> Result<Said, InsertError> {
    let asks: Vec<BlendAsk> = picks
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let options = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &options, cx).map(|d| (d.done.body, d.done.report.warnings))
}

/// The straight edge along x nearest the line at `y`, `z`.
fn along_x(b: &Brep, y: f64, z: f64) -> EdgeId {
    let off = |e: &scx_brep::Edge<'_>| {
        let (p, q) = (e.start().point(), e.end().point());
        if (p.x - q.x).abs() < 1.0 || (p.y - q.y).abs() + (p.z - q.z).abs() > 1e-6 {
            return f64::MAX;
        }
        10.0 * (p.z - z).abs() + (p.y - y).abs()
    };
    b.edges()
        .min_by(|a, c| off(a).total_cmp(&off(c)))
        .unwrap()
        .id()
}

/// What went wrong with `r`, held to the volume `want`: nothing where it is built, to `by`, the
/// Full check finds nothing and it has the notice `kept` of a foot that kept its place, or none.
fn wrong_said(
    what: &str,
    r: &Result<Said, InsertError>,
    (want, by): (f64, f64),
    kept: Option<(EdgeId, f64, f64)>,
) -> Option<String> {
    let said = match r {
        Err(e) => format!("{what}: refused: {e:.300}"),
        Ok((o, warnings)) => {
            let got = vol(o);
            let report = with_cx(|cx| scx_check::check(o, cx, scx_check::Scope::Full).unwrap());
            let notices: Vec<(Entity, f64, f64)> = warnings
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::StepFootKeptItsPlace { needs, has } => {
                        Some((w.entity, needs.mm(), has.mm()))
                    }
                    _ => None,
                })
                .collect();
            let told = match (kept, notices.as_slice()) {
                (None, []) => true,
                (Some((e, needs, has)), [(on, n, h)]) => {
                    *on == Entity::Edge(e) && (n - needs).abs() < 1e-7 && (h - has).abs() < 1e-9
                }
                _ => false,
            };
            if (got - want).abs() <= by && report.is_clean() && told {
                println!("right {what}: {got}, warned {warnings:?}");
                return None;
            }
            format!("{what}: {got}, not {want}; warned {warnings:?}; {report:?}")
        }
    };
    println!("WRONG {}", said.chars().take(500).collect::<String>());
    Some(said)
}

/// [`wrong_said`] with no notice.
fn wrong(what: &str, r: &Result<Said, InsertError>, want: f64, by: f64) -> Option<String> {
    wrong_said(what, r, (want, by), None)
}

/// Steps from a fifth of a radius high to two and a half, equal and unequal radii, and on treads
/// narrower than the round there: the section's length, width, floor, front and height, with the
/// top's radius and the foot's.
fn steps() -> Vec<(Step, f64, f64)> {
    let mut all = vec![(
        Step {
            len: 30.0,
            wide: 20.0,
            z0: 10.0,
            y: 8.114,
            h: 7.728,
        },
        7.307,
        7.307,
    )];
    for (t, f) in [(4.0, 4.0), (4.0, 2.0), (2.0, 4.0)] {
        // as low as a fifth of a radius, and either side of where the two just meet
        for h in [
            0.8, 2.0, 3.6, 4.0, 4.2, 5.0, 5.8, 5.9999, 6.0, 6.0001, 7.0, 7.8, 7.9999, 8.0, 8.0001,
            8.2, 10.0,
        ] {
            let s = Step {
                len: 30.0,
                wide: 40.0,
                z0: 10.0,
                y: 20.0,
                h,
            };
            all.push((s, t, f));
        }
    }
    for (tread, floor, h) in [
        (1.05, 8.0, 0.5),
        (1.0, 8.0, 0.5),
        (0.97, 8.0, 0.5),
        (0.7, 8.0, 0.5),
        (1.0, 8.0, 1.5),
        (0.97, 8.0, 1.5),
        (8.0, 1.05, 1.5),
        (8.0, 0.97, 1.5),
        (8.0, 0.9365, 1.5),
        (8.0, 0.936_492, 1.5),
        (8.0, 0.4, 0.5),
    ] {
        let s = Step {
            len: 10.0,
            wide: floor + tread,
            z0: 3.0,
            y: floor,
            h,
        };
        all.push((s, 1.0, 1.0));
    }
    all
}

/// Both edges of a step in one blend: the top's round where it is without the foot's, and the
/// foot's on it, at every height, whichever edge is picked first. On a step as high as both
/// radii or more they are the two rounds side by side.
#[test]
fn both_rounds_of_a_step_in_one_blend_keep_the_top_s_in_place() {
    let mut bad = Vec::new();
    for (s, t, f) in steps() {
        let b = s.body();
        let top = along_x(&b, s.y, s.z0 + s.h);
        let foot = along_x(&b, s.y, s.z0);
        let want = s.truth(t, f, true);
        for proofs in MODES {
            for (picks, over) in [
                ([(top, t), (foot, f)], EdgeOverflow::KeepEdges),
                ([(foot, f), (top, t)], EdgeOverflow::KeepEdges),
                ([(foot, f), (top, t)], EdgeOverflow::RollPast),
            ] {
                let first = if picks[0].0 == top { "top" } else { "foot" };
                let what = format!(
                    "h {} tread {:.2} floor {} radii {t} {f}, {first} picked first, {proofs:?}, {over:?}",
                    s.h,
                    s.wide - s.y,
                    s.y
                );
                let r = round(&b, &picks, over, proofs);
                bad.extend(wrong(&what, &r, want, 1e-3));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The same on the step with every face a NURBS surface.
#[test]
fn both_rounds_of_a_step_of_nets_are_the_step_s() {
    let mut bad = Vec::new();
    for (s, t, f) in steps() {
        let b = scx_bodyq::nurbs_twin(&s.body(), &[]).unwrap().body;
        let picks = [
            (along_x(&b, s.y, s.z0 + s.h), t),
            (along_x(&b, s.y, s.z0), f),
        ];
        for proofs in MODES {
            let what = format!(
                "nets, h {} tread {:.2} floor {} radii {t} {f}, {proofs:?}",
                s.h,
                s.wide - s.y,
                s.y
            );
            let r = round(&b, &picks, EdgeOverflow::RollPast, proofs);
            bad.extend(wrong(&what, &r, s.truth(t, f, true), 1e-3));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// One round after the other, each a blend of its own: the first asked keeps its place.
#[test]
fn rounds_of_a_low_step_in_turns_keep_the_first_asked() {
    let s = Step {
        len: 30.0,
        wide: 40.0,
        z0: 10.0,
        y: 20.0,
        h: 5.0,
    };
    let (high, low) = (s.z0 + s.h, s.z0);
    let mut bad = Vec::new();
    for proofs in MODES {
        for top_first in [true, false] {
            let [z, then] = if top_first { [high, low] } else { [low, high] };
            let b = s.body();
            let over = EdgeOverflow::RollPast;
            let (one, _) = round(&b, &[(along_x(&b, s.y, z), 4.0)], over, proofs).unwrap();
            let both = round(&one, &[(along_x(&one, s.y, then), 4.0)], over, proofs);
            let what = format!("top first {top_first}, {proofs:?}");
            bad.extend(wrong(&what, &both, s.truth(4.0, 4.0, top_first), 1e-3));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// On a floor too narrow for the foot's round beside the top's (one that touches it
/// `sqrt(3.75) - 1` from the riser) the foot's ball rests on the floor's far edge and the riser,
/// the top's round rolls on it, and the notice says how wide the floor would have to be (Brett,
/// D165). From the riser and the floor, radii 1 and the step 1.5 high: the foot's middle is
/// `1 - w` out and `sqrt(1 - (1 - w)^2)` up on a floor `w` wide, the top's 2 from it at 0.5.
#[test]
fn a_foot_round_wider_than_its_floor_keeps_its_place_and_says_so() {
    let needs = 3.75_f64.sqrt() - 1.0;
    let mut bad = Vec::new();
    for w in [0.936_491, 0.9364, 0.8, 0.5] {
        let s = Step {
            len: 10.0,
            wide: 8.0 + w,
            z0: 3.0,
            y: w,
            h: 1.5,
        };
        let (fy, fz) = (w - 1.0, (1.0 - (1.0 - w) * (1.0 - w)).sqrt());
        let ty = fy + (4.0 - (fz - 0.5) * (fz - 0.5)).sqrt();
        let want = s.section((1.0, 1.0), (fy, fz), (ty, 0.5));
        if w == 0.8 {
            assert!((want - 384.268_881).abs() < 1e-5, "{want}");
        }
        for nets in [false, true] {
            let mut b = s.body();
            if nets {
                b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            }
            let top = (along_x(&b, s.y, s.z0 + s.h), 1.0);
            let foot = (along_x(&b, s.y, s.z0), 1.0);
            for proofs in MODES {
                for over in OVER {
                    for picks in [[top, foot], [foot, top]] {
                        let first = if picks[0].0 == top.0 { "top" } else { "foot" };
                        let what = format!(
                            "floor {w}, nets {nets}, {first} picked first, {proofs:?}, {over:?}"
                        );
                        let r = round(&b, &picks, over, proofs);
                        bad.extend(wrong_said(
                            &what,
                            &r,
                            (want, 1e-3),
                            Some((foot.0, needs, w)),
                        ));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The five steps whose answer moved to the top's place (Brett, D165), as the figures shown to
/// him: radii of the top and the foot, height, floor and tread.
#[test]
fn the_steps_shown_with_the_ruling_have_its_figures() {
    let wide = |h| Step {
        len: 30.0,
        wide: 40.0,
        z0: 10.0,
        y: 20.0,
        h,
    };
    let low = |y, tread, h| Step {
        len: 10.0,
        wide: y + tread,
        z0: 3.0,
        y,
        h,
    };
    let mut bad = Vec::new();
    for (s, t, f, nets, want) in [
        (wide(4.0), 2.0, 4.0, false, 14_447.544_2),
        (wide(3.6), 2.0, 4.0, false, 14_197.253_3),
        (low(0.97, 8.0, 1.5), 1.0, 1.0, false, 388.623_7),
        (wide(2.0), 2.0, 4.0, true, 13_196.935_8),
        // the round takes the whole upper flat
        (low(8.0, 0.97, 0.5), 1.0, 1.0, false, 272.257_2),
    ] {
        let mut b = s.body();
        if nets {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        let picks = [
            (along_x(&b, s.y, s.z0), f),
            (along_x(&b, s.y, s.z0 + s.h), t),
        ];
        for proofs in MODES {
            let what = format!("radii {t} {f}, h {}, nets {nets}, {proofs:?}", s.h);
            let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
            bad.extend(wrong(&what, &r, want, 1e-3));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A hole through the upper flat and a seat raised on it, clear of the round: both stay as they
/// are, and the rest is the plain step's.
#[test]
fn a_hole_or_a_seat_on_the_upper_flat_stays_beside_a_low_step_s_rounds() {
    use core::f64::consts::PI;
    let s = Step {
        len: 10.0,
        wide: 12.0,
        z0: 3.0,
        y: 6.0,
        h: 1.5,
    };
    let on = |z: f64, h: f64| cylinder([5.0, 9.0, z], [0.0, 0.0, 1.0], 0.5, h);
    let plain = s.truth(1.0, 1.0, true);
    let high = s.z0 + s.h;
    let cases = [
        ("hole", cut(&s.body(), &on(-1.0, 9.0)), -0.25 * PI * high),
        ("seat", union(&s.body(), &on(3.5, 3.0)), 0.25 * PI * 2.0),
    ];
    let mut bad = Vec::new();
    for (name, b, more) in cases {
        let picks = [(along_x(&b, s.y, high), 1.0), (along_x(&b, s.y, s.z0), 1.0)];
        for proofs in MODES {
            for over in OVER {
                let r = round(&b, &picks, over, proofs);
                let what = format!("{name}, {proofs:?}, {over:?}");
                bad.extend(wrong(&what, &r, plain + more, 1e-3));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// solidcore's app test `riser_rounds_on_radial_concentric_treads_consume_the_riser`: a riser
/// from the circle of radius 11 out to that of 12.5, both treads curved about one axis. The top's
/// ball stays where it is alone, `r` behind the riser and `r` inside the outer circle, and the
/// foot's is `r` outside the inner one and `2 r` from it. The section by Green's theorem.
#[test]
fn both_rounds_of_a_step_between_two_circles_meet() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let part = extrude_xy(
        vec![
            arc([0.0, 0.0], 11.0, 0.0, FRAC_PI_2),
            line([0.0, 11.0], [0.0, 12.5]),
            arc([0.0, 0.0], 12.5, FRAC_PI_2, FRAC_PI_2),
            line([-12.5, 0.0], [11.0, 0.0]),
        ],
        vec![],
        0.0,
        10.0,
    );
    let picks = |r: f64| {
        [
            (edge_at(&part, [0.0, 12.5, 5.0]), r),
            (edge_at(&part, [0.0, 11.0, 5.0]), r),
        ]
    };
    let mut bad = Vec::new();
    for r in [0.75_f64, 1.0] {
        let (a, b) = (11.0 + r, 12.5 - r);
        let c2 = [-r, (b * b - r * r).sqrt()];
        let along = (a * a + b * b - 4.0 * r * r) / (2.0 * b);
        let across = ((a - along) * (a + along)).sqrt();
        let c1 = [
            (along * c2[0] + across * c2[1]) / b,
            (along * c2[1] - across * c2[0]) / b,
        ];
        let turn = |c: [f64; 2]| fmath::atan2(c[1], c[0]);
        let area = ((121.0 - r * r) * turn(c1)
            + (r * r - 156.25) * turn(c2)
            + 156.25 * PI
            + c1[0] * c2[1]
            - c1[1] * c2[0])
            / 2.0;
        for proofs in MODES {
            let made = round(&part, &picks(r), EdgeOverflow::RollPast, proofs);
            bad.extend(wrong(
                &format!("r {r}, {proofs:?}"),
                &made,
                10.0 * area,
                1e-6,
            ));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The floor of the step between two circles only `turn` degrees long, too short for the foot's
/// round beside the top's: as on a flat one it keeps its place, on the floor's far edge and the
/// riser, and says so. Volumes by Green's theorem over the arcs of that section. The length needed
/// is the arc from the riser to where a circle of radius 1 outside that of 11 and touching the
/// top's round meets it.
#[test]
fn a_foot_round_on_a_short_curved_floor_keeps_its_place_and_says_so() {
    use core::f64::consts::FRAC_PI_2;
    // the top's middle is 11.5 from the axis and 1 behind the riser, the foot's 12 and 2 from it
    let high = fmath::atan2((11.5_f64 * 11.5 - 1.0).sqrt(), -1.0);
    let cos: f64 = (11.5 * 11.5 + 144.0 - 4.0) / (2.0 * 11.5 * 12.0);
    let low = high - fmath::atan2((1.0 - cos * cos).sqrt(), cos);
    let needs = 11.0 * (FRAC_PI_2 - low);
    let mut bad = Vec::new();
    for (turn, want) in [
        (4.0_f64, 1_269.251_658),
        (3.0, 1_258.234_239),
        (2.0, 1_246.994_392),
    ] {
        let a0 = FRAC_PI_2 - turn.to_radians();
        let part = extrude_xy(
            vec![
                arc([0.0, 0.0], 11.0, a0, FRAC_PI_2 - a0),
                line([0.0, 11.0], [0.0, 12.5]),
                arc([0.0, 0.0], 12.5, FRAC_PI_2, FRAC_PI_2),
                line([-12.5, 0.0], [0.0, 0.0]),
                line([0.0, 0.0], [11.0 * fmath::cos(a0), 11.0 * fmath::sin(a0)]),
            ],
            vec![],
            0.0,
            10.0,
        );
        let foot = edge_at(&part, [0.0, 11.0, 5.0]);
        let picks = [(edge_at(&part, [0.0, 12.5, 5.0]), 1.0), (foot, 1.0)];
        let has = 11.0 * turn.to_radians();
        for proofs in MODES {
            for over in OVER {
                let r = round(&part, &picks, over, proofs);
                let what = format!("floor of {turn} degrees, {proofs:?}, {over:?}");
                bad.extend(wrong_said(
                    &what,
                    &r,
                    (want, 1e-5),
                    Some((foot, needs, has)),
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A stair of three low steps, every edge picked. Each tread lies between its own top and the next
/// foot as a riser does, wider than the two rounds or not; no foot keeps its place, and none says
/// so. Each step takes from the stair what it takes alone.
#[test]
fn a_stair_s_rounds_are_each_step_s_own() {
    let h = 0.5;
    let mut bad = Vec::new();
    for run in [2.2, 1.9, 1.5] {
        let wide = 6.0 + 3.0 * run;
        let mut b = block([0.0; 3], [10.0, wide, 3.0]);
        let mut plain = 30.0 * wide;
        for k in 0..3 {
            let (y, z) = (6.0 + run * f64::from(k), 3.0 + h * f64::from(k));
            b = union(&b, &block([0.0, y, z], [10.0, wide - y, h]));
            plain += 10.0 * h * (wide - y);
        }
        let mut picks = Vec::new();
        for k in 0..3 {
            let (y, z) = (6.0 + run * f64::from(k), 3.0 + h * f64::from(k));
            picks.extend([(along_x(&b, y, z + h), 1.0), (along_x(&b, y, z), 1.0)]);
        }
        let one = Step {
            len: 10.0,
            wide: 14.0,
            z0: 3.0,
            y: 6.0,
            h,
        };
        let taken = 10.0 * (3.0 * 14.0 + h * 8.0) - one.truth(1.0, 1.0, true);
        for proofs in MODES {
            let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
            let what = format!("stair, run {run}, {proofs:?}");
            bad.extend(wrong(&what, &r, plain - 3.0 * taken, 1e-3));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// An upper flat so narrow that the top's round ends short of where the two rounds would meet: the
/// foot's ball rests on the floor and on the far end of the top's round, which it covers.
#[test]
fn a_foot_round_past_a_short_top_round_rests_on_its_end() {
    let s = Step {
        len: 10.0,
        wide: 8.5,
        z0: 3.0,
        y: 8.0,
        h: 0.2,
    };
    // the top's round at the flat's far edge, half a radius along
    let z = s.h - 1.0 + 0.75_f64.sqrt();
    // from the foot's middle, at the height 1, out to that edge
    let out = (1.0 - (1.0 - z) * (1.0 - z)).sqrt();
    let under = out - (out * (1.0 - z) + fmath::atan2(out, 1.0 - z)) / 2.0;
    let want = s.len * (s.wide * s.z0 + under);
    let b = s.body();
    let picks = [
        (along_x(&b, s.y, s.z0 + s.h), 1.0),
        (along_x(&b, s.y, s.z0), 1.0),
    ];
    let mut bad = Vec::new();
    for proofs in MODES {
        for over in OVER {
            let r = round(&b, &picks, over, proofs);
            bad.extend(wrong(&format!("{proofs:?}, {over:?}"), &r, want, 1e-6));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A wall stands behind the upper flat, nearer than the top's round is wide. On a step lower than
/// the radius the round takes the flat whole and runs into the wall; on a higher one the wall's
/// foot is kept where edges are to be kept, as for the top's round alone, and rolled past where
/// they are not.
#[test]
fn a_low_step_s_rounds_before_a_wall() {
    let mut bad = Vec::new();
    for (tread, h, over, want) in [
        (0.97, 0.5, EdgeOverflow::RollPast, 552.257_234),
        (0.8, 0.5, EdgeOverflow::RollPast, 546.320_604),
        (0.97, 1.5, EdgeOverflow::RollPast, 603.173_733),
        (0.8, 1.5, EdgeOverflow::RollPast, 595.537_102),
    ] {
        let s = Step {
            len: 10.0,
            wide: 10.0 + tread,
            z0: 3.0,
            y: 6.0,
            h,
        };
        let wall = block([0.0, 6.0 + tread, 3.0], [10.0, 4.0, h + 5.0]);
        let b = union(&s.body(), &wall);
        let picks = [
            (along_x(&b, s.y, s.z0 + h), 1.0),
            (along_x(&b, s.y, s.z0), 1.0),
        ];
        for proofs in MODES {
            let r = round(&b, &picks, over, proofs);
            let what = format!("wall behind {tread}, h {h}, {proofs:?}, {over:?}");
            bad.extend(wrong(&what, &r, want, 1e-4));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// On the step 0.5 high before that wall no ball of 1 keeps the wall's foot: asked to keep edges
/// the rounds roll past it all the same, and say so on the top's edge (PF9073 with PF9129).
#[test]
fn a_low_step_s_round_past_a_wall_s_foot_says_so() {
    for (tread, want) in [(0.97, 552.257_234), (0.8, 546.320_604)] {
        let s = Step {
            len: 10.0,
            wide: 10.0 + tread,
            z0: 3.0,
            y: 6.0,
            h: 0.5,
        };
        let wall = block([0.0, 6.0 + tread, 3.0], [10.0, 4.0, 5.5]);
        let b = union(&s.body(), &wall);
        let (top, foot) = (along_x(&b, s.y, 3.5), along_x(&b, s.y, s.z0));
        for picks in [[(top, 1.0), (foot, 1.0)], [(foot, 1.0), (top, 1.0)]] {
            for proofs in MODES {
                let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
                assert_eq!(wrong("before a wall", &r, want, 1e-4), None);
                let (_, warnings) = r.unwrap();
                let rolled = WarningKind::PickNotHonoured {
                    why: NotHonoured::EdgeRolledPast,
                };
                let past = |w: &Warning| w.kind == rolled && w.entity == Entity::Edge(top);
                assert!(
                    warnings.iter().any(past),
                    "{tread} {proofs:?}: {warnings:?}"
                );
            }
        }
    }
}

/// A square post on a slab, or a pocket in it, its uprights already round: every edge of its foot
/// and its top is picked, each a smooth loop. The two rounds meet as on a straight step all the
/// way round. At a height the section is a square with round corners, both offset by what the
/// step's section stands off the riser there. (Lower than the radius the loops are refused by
/// name.)
#[test]
fn a_low_round_cornered_post_s_loops_meet_all_round() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let corner = 1.5;
    let (half, inner) = (3.0, 3.0 - corner);
    let plan = || {
        let turned = |[x, y]: [f64; 2], k: u32| match k {
            0 => [x, y],
            1 => [-y, x],
            2 => [-x, -y],
            _ => [y, -x],
        };
        let mut out = Vec::new();
        for k in 0..4 {
            out.push(line(turned([half, -inner], k), turned([half, inner], k)));
            out.push(arc(
                turned([inner, inner], k),
                corner,
                f64::from(k) * FRAC_PI_2,
                FRAC_PI_2,
            ));
        }
        out
    };
    let slab = block([-12.0, -12.0, -5.0], [24.0, 24.0, 5.0]);
    let mut bad = Vec::new();
    for post in [true, false] {
        for h in [1.0, 1.5] {
            let (b, low, high) = if post {
                (union(&slab, &extrude_xy(plan(), vec![], 0.0, h)), 0.0, h)
            } else {
                (cut(&slab, &extrude_xy(plan(), vec![], -h, 1.0)), -h, 0.0)
            };
            let rim = |z: f64| -> Vec<(EdgeId, f64)> {
                let on = |p: scx_num::vector3d::Point3| {
                    (p.z - z).abs() < 1e-9 && p.x.abs().max(p.y.abs()) < 4.0
                };
                b.edges()
                    .filter(|e| on(e.start().point()) && on(e.end().point()))
                    .map(|e| (e.id(), 1.0))
                    .collect()
            };
            let picks = [rim(high), rim(low)].concat();
            assert_eq!(picks.len(), 16);
            // the riser's stand-off at `z`, positive into the step: the top's middle 1 behind it
            let off = (4.0 - (2.0 - h) * (2.0 - h)).sqrt();
            let stands = |z: f64| {
                if z < h / 2.0 {
                    1.0 - off + (1.0 - (1.0 - z) * (1.0 - z)).max(0.0).sqrt()
                } else {
                    1.0 - (1.0 - (z - h + 1.0) * (z - h + 1.0)).max(0.0).sqrt()
                }
            };
            let n = 200_000_u32;
            let dz = h / f64::from(n);
            let sum: f64 = (0..n)
                .map(|i| {
                    let d = stands((f64::from(i) + 0.5) * dz);
                    let d = if post { -d } else { d };
                    let (a, r) = (half + d, corner + d);
                    4.0 * a * a - (4.0 - PI) * r * r
                })
                .sum();
            let want = if post { sum * dz } else { -sum * dz } + 2880.0;
            for proofs in MODES {
                let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
                let what = format!("post {post}, h {h}, {proofs:?}");
                bad.extend(wrong(&what, &r, want, 1e-3));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The loops of a square post with its uprights picked too: its corners are made of all their
/// rounds at once, so the rule for one step does not reach it, and it is refused.
#[test]
fn a_low_post_s_loops_with_its_uprights_are_not_a_step_s() {
    let slab = block([-12.0, -12.0, -5.0], [24.0, 24.0, 5.0]);
    let b = union(&slab, &block([-3.0, -3.0, 0.0], [6.0, 6.0, 1.0]));
    let picks: Vec<(EdgeId, f64)> = b
        .edges()
        .filter(|e| {
            let on = |p: scx_num::vector3d::Point3| p.x.abs().max(p.y.abs()) < 4.0 && p.z > -1.0;
            on(e.start().point()) && on(e.end().point())
        })
        .map(|e| (e.id(), 1.0))
        .collect();
    assert_eq!(picks.len(), 12);
    for proofs in MODES {
        let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
        assert!(r.is_err(), "{proofs:?}: {:?}", r.map(|(o, _)| vol(&o)));
    }
}

/// A step of nets with geometry promotion on is its planes' and follows the rule. With it off no
/// net is read as a plane, so the rule is not asked and the step answers as without it: refused by
/// name, never built with the other round in its place. A step of planes does not read the setting.
#[test]
fn a_low_step_of_nets_is_the_rule_s_only_where_they_are_read_as_planes() {
    let s = Step {
        len: 30.0,
        wide: 40.0,
        z0: 10.0,
        y: 20.0,
        h: 2.0,
    };
    let mut bad = Vec::new();
    for nets in [true, false] {
        let mut b = s.body();
        if nets {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        let picks = [
            (along_x(&b, s.y, s.z0), 4.0),
            (along_x(&b, s.y, s.z0 + s.h), 2.0),
        ];
        for proofs in MODES {
            for off in [false, true] {
                for over in OVER {
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(off);
                    let r = round_as(&b, &picks, over, &settings);
                    let what = format!("nets {nets}, promotion off {off}, {proofs:?}, {over:?}");
                    if nets && off {
                        assert!(
                            matches!(r, Err(InsertError::Unrolled { .. })),
                            "{what}: {:?}",
                            r.map(|(o, _)| vol(&o))
                        );
                    } else {
                        bad.extend(wrong(&what, &r, 13_196.935_8, 1e-3));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A post with one upright round and the loops of its two sides beside it picked, smooth all the
/// way: the step's own. With the sharp upright at the far end of one side picked too, that corner
/// is reached from the other side only through the round: the rule is not asked there either.
#[test]
fn a_picked_corner_past_a_smooth_turn_keeps_the_rule_away() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let (h, mid) = (1.0, 1.5 + 1.5 * 0.5_f64.sqrt());
    let plan = vec![
        line([3.0, -3.0], [3.0, 1.5]),
        arc([1.5, 1.5], 1.5, 0.0, FRAC_PI_2),
        line([1.5, 3.0], [-3.0, 3.0]),
        line([-3.0, 3.0], [-3.0, -3.0]),
        line([-3.0, -3.0], [3.0, -3.0]),
    ];
    let slab = block([-12.0, -12.0, -5.0], [24.0, 24.0, 5.0]);
    let b = union(&slab, &extrude_xy(plan, vec![], 0.0, h));
    let mut picks: Vec<(EdgeId, f64)> = [h, 0.0]
        .into_iter()
        .flat_map(|z| [[3.0, 0.0, z], [mid, mid, z], [0.0, 3.0, z]])
        .map(|p| (edge_at(&b, p), 1.0))
        .collect();
    // the section at each height: both sides stand in by the step's section, and the round's radius
    // with them
    let off = 3.0_f64.sqrt();
    let n = 200_000_u32;
    let dz = h / f64::from(n);
    let sum: f64 = (0..n)
        .map(|i| {
            let z = (f64::from(i) + 0.5) * dz;
            let d = if z < 0.5 {
                1.0 - off + (1.0 - (1.0 - z) * (1.0 - z)).max(0.0).sqrt()
            } else {
                1.0 - (1.0 - z * z).max(0.0).sqrt()
            };
            (6.0 - d) * (6.0 - d) - (1.0 - PI / 4.0) * (1.5 - d) * (1.5 - d)
        })
        .sum();
    let mut bad = Vec::new();
    for proofs in MODES {
        let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
        bad.extend(wrong(&format!("{proofs:?}"), &r, 2880.0 + sum * dz, 1e-3));
    }
    assert!(bad.is_empty(), "{bad:#?}");
    picks.push((edge_at(&b, [-3.0, 3.0, h / 2.0]), 1.0));
    for proofs in MODES {
        let r = round(&b, &picks, EdgeOverflow::KeepEdges, proofs);
        assert!(r.is_err(), "{proofs:?}: {:?}", r.map(|(o, _)| vol(&o)));
    }
}
