// Written for solidcorex. Apache-2.0.
//! Row `PF8876`: a round or a chamfer as wide as a column's side, where the shelf the column stands
//! on slopes and runs on into a tangent arc. The column is 10 x 10 up to z 45, its shelf goes
//! through (y 10, z 20) and falls towards the front, y 0. The blend of its upright edge runs on
//! down over the slope and the arc in turn, at every size up to the side's whole width: at that
//! width it stopped on the slope's plane carried on, a body with nothing said.
//!
//! What a blend takes is its width across the column at each `y` times the column's height above the
//! shelf there, by quadrature: no kernel in it. At slope 0.5, joint 9 and radius 18 a round of 10 takes
//! 565.469856 and a chamfer of 10 1361.036219, by a second integral over the other axis too.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stdout
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{arc, block, edges_at, extrude_in, frame, line, mm, union, vol, with_cx};

/// The shelf of a column's part: falling `slope` a length from (y 10, z 20) to `joint`, then a tangent
/// arc of radius `front` bending down (a crest) or, below 0, up (a hollow).
#[derive(Debug, Clone, Copy)]
struct Shelf {
    slope: f64,
    joint: f64,
    front: f64,
}

impl Shelf {
    fn at_joint(self) -> f64 {
        20.0 - self.slope * (10.0 - self.joint)
    }

    /// The arc's centre and radius.
    fn circle(self) -> ([f64; 2], f64) {
        let r = self.front;
        let l = fmath::hypot(self.slope, 1.0);
        let c = [self.joint + r * self.slope / l, self.at_joint() - r / l];
        (c, r.abs())
    }

    /// The shelf's height at `y`.
    fn height(self, y: f64) -> f64 {
        if y >= self.joint {
            return 20.0 - self.slope * (10.0 - y);
        }
        let (c, r) = self.circle();
        c[1] + self.front.signum() * (r * r - (y - c[0]) * (y - c[0])).sqrt()
    }

    /// The column, 10 x 10 to z 45, joined to the base with this top.
    fn part(self) -> Brep {
        let w = [self.joint, self.at_joint()];
        let foot = [0.0, self.height(0.0)];
        assert!(foot[1] > 6.0, "{self:?}");
        let (c, r) = self.circle();
        let of = |p: [f64; 2]| fmath::atan2(p[1] - c[1], p[0] - c[0]);
        let turn = of(foot) - of(w);
        let turn = turn - 2.0 * PI * (turn / (2.0 * PI)).round();
        let back = 20.0 + 10.0 * self.slope;
        let outline = vec![
            line([0.0, 0.0], [20.0, 0.0]),
            line([20.0, 0.0], [20.0, back]),
            line([20.0, back], w),
            arc(c, r, of(w), turn),
            line(foot, [0.0, 0.0]),
        ];
        let side = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        union(
            &extrude_in(&side, outline, Vec::new(), 0.0, 20.0),
            &block([0.0, 0.0, 5.0], [10.0, 10.0, 40.0]),
        )
    }

    /// What a round or chamfer of `d` takes off: its width at each `y` times the column's height there.
    fn removed(self, round: bool, d: f64) -> f64 {
        let width = |t: f64| {
            if round {
                d - (d * d - (d - t) * (d - t)).max(0.0).sqrt()
            } else {
                d - t
            }
        };
        let to = d.min(10.0);
        let turn = (10.0 - self.joint).min(to);
        // t = a + (b - a) sin^2 u: smooth at both ends
        let part = |a: f64, b: f64| {
            let n = 2000_u32;
            let h = 0.5 * PI / f64::from(n);
            let mut sum = 0.0;
            for i in 0..=n {
                let k = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                let u = f64::from(i) * h;
                let (s, c) = (fmath::sin(u), fmath::cos(u));
                let t = a + (b - a) * s * s;
                sum += k * width(t) * (45.0 - self.height(10.0 - t)) * 2.0 * s * c * (b - a);
            }
            sum * h / 3.0
        };
        part(0.0, turn) + part(turn, to)
    }
}

fn blended(
    b: &Brep,
    e: &[EdgeId],
    round: bool,
    d: f64,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: e.to_vec(),
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|m| m.done.body)
}

fn upright(b: &Brep) -> Vec<EdgeId> {
    edges_at(b, &[[10.0, 10.0, 35.0]])
}

/// What is wrong with the blend of `d` on `b`, `shelf`'s part: refused, another volume than the
/// integral's, or not clean. `None` where it is right.
fn wrong(shelf: Shelf, b: &Brep, round: bool, d: f64, proofs: Proofs) -> Option<String> {
    let got = match blended(b, &upright(b), round, d, proofs) {
        Ok(got) => got,
        Err(x) => return Some(format!("{x:?}").chars().take(300).collect()),
    };
    let clean = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap()).is_clean();
    let (took, want) = (vol(b) - vol(&got), shelf.removed(round, d));
    ((took - want).abs() > 1e-6 || !clean).then(|| format!("{took} for {want}, clean {clean}"))
}

/// Each of `shelves` blended at each of `sizes`, both ways and in both modes: a line for each that is
/// not the body the integral gives, clean.
fn missed(shelves: &[Shelf], sizes: &[f64]) -> Vec<String> {
    let mut out = Vec::new();
    for &shelf in shelves {
        let b = shelf.part();
        for &d in sizes {
            for round in [true, false] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    if let Some(got) = wrong(shelf, &b, round, d, proofs) {
                        out.push(format!("{shelf:?} {d} round {round} {proofs:?}: {got}"));
                    }
                }
            }
        }
    }
    out
}

/// A blend as wide as the side runs down over the slope and the arc: crests of three radii and a
/// hollow, the joint near the column's back, halfway and near the front, slopes both ways.
#[test]
fn a_blend_as_wide_as_the_side_runs_on_over_the_arc_a_slope_ends_in() {
    let shelf = |slope, joint, r| Shelf {
        slope,
        joint,
        front: r,
    };
    let shelves = [
        shelf(0.5, 9.0, 18.0),
        shelf(0.25, 5.0, -30.0),
        shelf(0.8, 1.0, 40.0),
        shelf(-0.5, 9.0, 12.0),
    ];
    let missed = missed(&shelves, &[10.0 - 1e-6, 10.0]);
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// The same side blended just past, at and just short of the joint, where the rail crosses the seam
/// between the slope and the arc.
#[test]
fn a_blend_whose_rail_meets_the_seam_of_slope_and_arc_builds() {
    let shelf = Shelf {
        slope: 0.5,
        joint: 5.0,
        front: 18.0,
    };
    let missed = missed(&[shelf], &[5.0 - 1e-3, 5.0, 5.0 + 1e-3]);
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}
