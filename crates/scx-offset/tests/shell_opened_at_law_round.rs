// Written for solidcorex. Apache-2.0.
//! A prism's sharp upright edge rounded by a law of two radii and shelled open at the round
//! (solidcore's test of #37586; row PF7800). Each side wall runs on, its inner plane as it is, to
//! the round, as beside a constant round: on the cone the rolling ball leaves, the two arms of a
//! parabola. solidcore ends the walls square at a law's round and runs them on at a constant one.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_brep::op::Proofs;
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_num::fmath::{asin, cos, sin, tan};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc_b12::{counts, edge_at, extrude_xy, mm, p3, polygon, rel, vol, with_cx};

/// The prism's two long sides.
const SIDE: f64 = 60.0;

/// A prism's sharp edge: its angle in degrees, its length, the radii at its foot and its top,
/// and the wall.
#[derive(Debug, Clone, Copy)]
struct Prism {
    degrees: f64,
    length: f64,
    radii: [f64; 2],
    wall: f64,
}

/// The rows of solidcore's test: angle, length, the two radii and the wall.
const ROWS: [(f64, f64, f64, f64, f64); 3] = [
    (28.631_623_812_979_64, 12.0, 4.3025, 7.8807, 2.5591),
    (37.710_814_528_616_45, 5.0, 1.9657, 5.0883, 0.949),
    (41.238_262_201_499_104, 8.0, 2.2777, 5.576, 1.5197),
];

impl Prism {
    fn half(self) -> f64 {
        self.degrees.to_radians() / 2.0
    }

    fn slope(self) -> f64 {
        (self.radii[1] - self.radii[0]) / self.length
    }

    /// The prism, its edge rounded: by a law, equal ends included.
    fn rounded(self) -> Brep {
        let angle = 2.0 * self.half();
        let far = [SIDE * cos(angle), SIDE * sin(angle)];
        let b = extrude_xy(polygon(&[[0.0; 2], [SIDE, 0.0], far]), 0.0, self.length);
        let foot = b
            .vertices()
            .find(|v| (v.point() - p3([0.0; 3])).length() < 1e-9)
            .unwrap()
            .id();
        let (measure, round) = (Measure::Radius, LawRound::RollingBall);
        let law = EdgeLaw::new(measure, round, &self.radii.map(mm), foot).unwrap();
        let ask = BlendAsk {
            edges: vec![edge_at(&b, [0.0, 0.0, 0.5 * self.length])],
            size: Size::law(law),
            section: Section::Circle,
        };
        with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body
    }

    /// The area between the round and the two planes `wall` in from the sides, on the sharp
    /// edge's side of the round, where the round's radius is `r`.
    ///
    /// The balls touch both sides, their centres on a line through the point of the edge where
    /// the radius is 0: they leave a cone round it. With `m` the radius gained along the edge and
    /// `h` half its angle, the cone's section at radius 1, `x` along the bisector, is
    /// `K y^2 = (m^2 - 1) x^2 + 2 x / sin h - cot^2 h`, `K = 1 + m^2 cot^2 h`. The planes
    /// `y = x tan h - q` cut it at the smaller root of a quadratic; the area under the arc
    /// up to there has a closed form.
    fn corner(self, r: f64, wall: f64) -> f64 {
        let (h, m) = (self.half(), self.slope());
        let (s, t, q) = (sin(h), tan(h), wall / r / cos(h));
        let (cot2, c) = (1.0 / (t * t), 1.0 - m * m);
        let k = 1.0 + m * m * cot2;
        let (a, b) = (c + k * t * t, 1.0 / s + k * t * q);
        let x = (b - (b * b - a * (cot2 + k * q * q)).max(0.0).sqrt()) / a;
        let y = x * t - q;
        if y <= 0.0 {
            return 0.0; // the walls meet before the round
        }
        let (a, b) = (1.0 / (s * s) - c * cot2, c * k);
        let under =
            y / 2.0 * (a - b * y * y).sqrt() + a / (2.0 * b.sqrt()) * asin(y * (b / a).sqrt());
        2.0 * r * r * ((y / s - under) / c - (y * y / 2.0 + q * y) / t)
    }

    /// The volume between two heights of what the walls `wall` in leave inside, up to the round.
    fn inside(self, [low, high]: [f64; 2], wall: f64) -> f64 {
        let (h, n) = (self.half(), 200);
        let depth = SIDE * cos(h) - wall - wall / sin(h);
        let step = (high - low) / f64::from(n);
        let corners: f64 = (0..=n)
            .map(|i| {
                let r = self.radii[0] + self.slope() * (low + step * f64::from(i));
                let weight = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                weight * self.corner(r, wall)
            })
            .sum();
        depth * depth * tan(h) * (high - low) - corners * step / 3.0
    }

    /// Shelled open at its round.
    fn shelled(self, proofs: Proofs) -> Result<Brep, String> {
        let b = self.rounded();
        let open: Vec<FaceId> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(open.len(), 1);
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new().with_proofs(proofs);
        let mut scratch = scx_brep::op::Scratch::new();
        let stop = scx_num::budget::Stop::new();
        let trace = scx_brep::op::NoTrace;
        let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
        shell(&b, &open, mm(-self.wall), Join::Extend, &mut cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    }
}

#[test]
fn walls_run_on_to_a_round_of_two_radii_as_to_a_constant_one() {
    let mut wrong = Vec::new();
    for (degrees, length, small, large, wall) in ROWS {
        for radii in [[large, large], [small, large], [large, small]] {
            let p = Prism {
                degrees,
                length,
                radii,
                wall,
            };
            let round = p.inside([0.0, length], 0.0);
            assert!(rel(vol(&p.rounded()), round) < 1e-9, "{p:?}");
            let want = round - p.inside([wall, length - wall], wall);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                match p.shelled(proofs) {
                    Err(e) => wrong.push(format!("{p:?} {proofs:?}: {e:.300}")),
                    Ok(made) => {
                        let r = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                        let clean = r.is_clean() && r.class == Class::Solid;
                        let (got, faces) = (vol(&made), counts(&made)[0]);
                        if !clean || rel(got, want) > 1e-9 || faces != 11 {
                            wrong.push(format!(
                                "{p:?} {proofs:?}: {got} against {want}, {faces} faces, clean {clean}"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Walls that meet each other before the round over the part of the opening where its radius is
/// small: the opening ends where they do. The ends of the wall's edge there pass each other, and
/// it flips between the two walls (row PF9058). Refused before.
#[test]
fn walls_that_meet_before_the_round_over_part_of_its_height_open_the_rest() {
    let prism = |radii| Prism {
        degrees: 41.238_262_201_499_104,
        length: 8.0,
        radii,
        wall: 1.5197,
    };
    // The walls meet on the way from the foot to where the round's radius lets them part.
    let p = prism([1.6, 5.576]);
    let (low, high) = (p.wall, p.length - p.wall);
    let (mut met, mut apart) = (low, high);
    for _ in 0..60 {
        let mid = 0.5 * (met + apart);
        if p.corner(p.radii[0] + p.slope() * mid, p.wall) > 0.0 {
            apart = mid;
        } else {
            met = mid;
        }
    }
    let want = p.inside([0.0, p.length], 0.0)
        - p.inside([low, met], p.wall)
        - p.inside([met, high], p.wall);
    for radii in [[1.6, 5.576], [5.576, 1.6]] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = prism(radii).shelled(proofs).unwrap();
            let r = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            assert!(
                r.is_clean() && r.class == Class::Solid,
                "{radii:?} {proofs:?}"
            );
            let got = vol(&made);
            assert!(
                rel(got, want) < 1e-9,
                "{radii:?} {proofs:?}: {got} for {want}"
            );
            assert_eq!(counts(&made)[0], 11);
        }
    }
}
