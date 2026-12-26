// Written for solidcorex. Apache-2.0.
//! Row `PF7932`: a drum's rim rounded beside a boss flush with its top, the boss's wall touching
//! the round's rail on the top at one point (`16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5`
//! in plain values). The round closes on that point from both sides, so its two rail ends there
//! are one place. Each is the least distance of the rail to the boss's rim, which is flat about
//! the touch: read on the traced foot, wavering by 3e-12, the two ends passed each other by
//! 1.09e-5, past the zone, and the round face covered its place twice.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Size, SurfaceExtension, blend_with};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{SEAM_ANGLE, arc, extrude_xy, mm, union, vol, with_cx};

/// The drum's radius and height, the boss's radius and height, and the round's radius. The boss
/// stands at `DRUM - ROUND + BOSS` from the drum's axis: its wall touches the rail, not a zone off.
const DRUM: f64 = 50.0;
const TALL: f64 = 20.0;
const BOSS: f64 = 5.5;
const DEEP: f64 = 12.0;
const ROUND: f64 = 0.5;

const MODES: [(Proofs, SurfaceExtension); 4] = [
    (Proofs::Sample, SurfaceExtension::Tangent),
    (Proofs::Sample, SurfaceExtension::Follow),
    (Proofs::Prove, SurfaceExtension::Tangent),
    (Proofs::Prove, SurfaceExtension::Follow),
];

/// A post about `c`, from `z0` to `z1`, its wall in two halves as the case's is stored.
fn halved(c: [f64; 2], r: f64, [z0, z1]: [f64; 2]) -> Brep {
    let half = |from: f64| arc(c, r, SEAM_ANGLE + from, PI);
    extrude_xy(vec![half(0.0), half(PI)], Vec::new(), z0, z1)
}

/// Half the angle the boss covers of the circle of radius `rho` about the drum's axis.
fn half_covered(rho: f64) -> f64 {
    let d = DRUM - ROUND + BOSS;
    fmath::acos(((rho * rho + d * d - BOSS * BOSS) / (2.0 * rho * d)).clamp(-1.0, 1.0))
}

/// The volume of the part rounded `r`: the drum, the boss outside it, less the rim's drop
/// `r - sqrt(r^2 - s^2)` at `DRUM - r + s` over the angle the boss leaves open. By Simpson's rule
/// in `a`, `s = r sin a`, which takes out the root at the wall.
fn expected(r: f64) -> f64 {
    let d = DRUM - ROUND + BOSS;
    // the lens of the two circles
    let x = (d * d + DRUM * DRUM - BOSS * BOSS) / (2.0 * d);
    let cap = |q: f64, h: f64| q * q * fmath::acos(h / q) - h * (q * q - h * h).sqrt();
    let lens = cap(DRUM, x) + cap(BOSS, d - x);
    let n = 20_000_u32;
    let step = FRAC_PI_2 / f64::from(n);
    let f = |a: f64| {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let rho = DRUM - r + r * s;
        r * (1.0 - c) * rho * 2.0 * (PI - half_covered(rho)) * r * c
    };
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(f64::from(i) * step)
        })
        .sum();
    PI * DRUM * DRUM * TALL + (PI * BOSS * BOSS - lens) * DEEP - sum * step / 3.0
}

/// The arcs of the drum's top rim.
fn rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let round = matches!(
                e.shape(),
                EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if (c.radius().mm() - DRUM).abs() < 1e-9
            );
            round
                && [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().z - TALL).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// How many faces lie in the plane of the drum's top.
fn tops_of(b: &Brep) -> usize {
    b.faces()
        .filter(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - TALL).abs() < 1e-9)
        })
        .count()
}

/// Row `PF6136`: the boss's wall stops at the drum's, so by default the round would end on that
/// wall's tangent plane, which leans to the rim. No cap of a curved edge leans yet: the round ends on
/// the boss's wall carried on under either choice, and under the default the result says so.
#[test]
fn a_rim_round_closes_on_the_point_where_a_boss_touches_its_rail() {
    let mut missed = Vec::new();
    // where the boss stands about the drum: the corpus case's place, and beside, across from
    // and past the drum's seam. There the drum's top and the boss's meet at the touch alone and
    // are a face each; a round a hair smaller leaves them one face through a neck 6.3e-3 wide, and
    // one a hair larger closes on the touch as well
    for (turn, r, tops) in [
        (1.205_848, ROUND, 2),
        (0.3, ROUND, 2),
        (2.5, ROUND, 2),
        (4.1, ROUND, 2),
        (1.205_848, 0.499_999, 1),
        (1.205_848, 0.500_001, 2),
    ] {
        let want = expected(r);
        let d = DRUM - ROUND + BOSS;
        let at = [d * fmath::cos(turn), d * fmath::sin(turn)];
        let b = union(
            &halved([0.0; 2], DRUM, [0.0, TALL]),
            &halved(at, BOSS, [TALL - DEEP, TALL]),
        );
        let ask = BlendAsk {
            edges: rim(&b),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        for (proofs, picked) in MODES {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let asks = [ask.clone()];
            let options = BlendOptions {
                surface_extension: picked,
                ..BlendOptions::default()
            };
            match blend_with(&b, &asks, &options, &mut cx) {
                Ok(m) => {
                    let follows = |k: &WarningKind| {
                        matches!(
                            k,
                            WarningKind::PickNotHonoured {
                                why: NotHonoured::EndFollowsFace { .. }
                            }
                        )
                    };
                    let said = m.done.report.warnings.iter().filter(|w| follows(&w.kind));
                    let (said, want_said) = (said.count(), picked == SurfaceExtension::Tangent);
                    if (said > 0) != want_said {
                        missed.push(format!(
                            "{turn} {r} {proofs:?} {picked:?}: said {said} times"
                        ));
                    }
                    let out = m.done.body;
                    let v = vol(&out);
                    if (v - want).abs() > 1e-4 {
                        missed.push(format!(
                            "{turn} {r} {proofs:?} {picked:?}: {v:.9} vs {want:.9}"
                        ));
                    }
                    let n = tops_of(&out);
                    if n != tops {
                        missed.push(format!(
                            "{turn} {r} {proofs:?} {picked:?}: {n} faces on top, not {tops}"
                        ));
                    }
                    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
                    if !(report.is_clean() && report.class == Class::Solid) {
                        let said = format!("{report:?}").chars().take(600).collect::<String>();
                        missed.push(format!("{turn} {r} {proofs:?} {picked:?}: {said}"));
                    }
                }
                Err(e) => missed.push(format!("{turn} {r} {proofs:?} {picked:?}: {e:?}")),
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}
