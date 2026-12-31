// Written for solidcorex. Apache-2.0.
//! Two rounds of unlike radii at a corner whose two walls lean by unlike angles, small beside
//! the length of their edges (row `PF12713`, issue #3437). The shallower round's side rail
//! crosses the deeper round in a stretch about as long as the radius, and is met there however
//! long the rail is.
//!
//! The part is four sided: two top edges `long` from the corner, `turn` between them, each with
//! an upright end face square to it, and a wall under each that goes out by `tan(lean)` for each
//! unit down.
//!
//! **Truth.** At each depth `h` the part's outline is those four sides, each wall drawn back
//! where its round stands: a round of radius `r` touches the top `d = r tan(45° - lean/2)` in
//! from the edge and the wall as far down it, and stands `√(h (2 r - h)) - d` out of the edge
//! between. The volume is the integral of the outline's area over the depth.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::two_end_faces::{edge_at, polyhedron, sound, vol};

const HIGH: f64 = 20.0;

struct Part {
    turn: f64,
    lean: [f64; 2],
    long: f64,
}

impl Part {
    /// The four corners of the outline at depth `h`, from the rounded corner on, its walls `out`
    /// of the top edges.
    fn outline(&self, out: [f64; 2]) -> [[f64; 2]; 4] {
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        // each side as its outward normal and how far out it stands
        let sides = [
            ([0.0, -1.0], out[0]),
            ([1.0, 0.0], self.long),
            ([c, s], self.long),
            ([-s, c], out[1]),
        ];
        core::array::from_fn(|i| {
            let ((m, a), (n, b)) = (sides[(i + 3) % 4], sides[i]);
            let det = m[0] * n[1] - m[1] * n[0];
            [(a * n[1] - b * m[1]) / det, (b * m[0] - a * n[0]) / det]
        })
    }

    fn at(&self, h: f64) -> [f64; 2] {
        self.lean.map(|l| h * fmath::tan(l))
    }

    fn body(&self) -> scx_brep::Brep {
        let points: Vec<Point3> = [0.0, HIGH]
            .into_iter()
            .flat_map(|h| self.outline(self.at(h)).map(|[x, y]| Point3::new(x, y, -h)))
            .collect();
        polyhedron(
            &points,
            &[
                &[0, 1, 2, 3],
                &[7, 6, 5, 4],
                &[1, 0, 4, 5],
                &[2, 1, 5, 6],
                &[3, 2, 6, 7],
                &[0, 3, 7, 4],
            ],
        )
    }

    fn area(&self, r: [f64; 2], h: f64) -> f64 {
        let mut out = self.at(h);
        for ((o, r), l) in out.iter_mut().zip(r).zip(self.lean) {
            let d = r * fmath::tan(FRAC_PI_4 - l / 2.0);
            if h < d * fmath::cos(l) {
                *o = (h * (2.0 * r - h)).sqrt() - d;
            }
        }
        let q = self.outline(out);
        (0..4)
            .map(|i| {
                let (a, b) = (q[i], q[(i + 1) % 4]);
                0.5 * (a[0] * b[1] - a[1] * b[0])
            })
            .sum()
    }

    /// The integral of [`Part::area`], by Simpson's rule between the rounds' feet, each stretch
    /// `h = a + (b - a) s² (3 - 2 s)`, which takes the square root at the top out.
    fn volume(&self, r: [f64; 2]) -> f64 {
        const N: u32 = 1000;
        let foot = |k: usize| {
            let l = self.lean[k];
            r[k] * fmath::tan(FRAC_PI_4 - l / 2.0) * fmath::cos(l)
        };
        let (f, g) = (foot(0).min(foot(1)), foot(0).max(foot(1)));
        [[0.0, f], [f, g], [g, HIGH]]
            .into_iter()
            .map(|[a, b]| {
                let step = 1.0 / f64::from(N);
                (0..=N)
                    .map(|i| {
                        let s = f64::from(i) * step;
                        let w = match i {
                            0 | N => 1.0,
                            _ if i % 2 == 1 => 4.0,
                            _ => 2.0,
                        };
                        let h = a + (b - a) * s * s * (3.0 - 2.0 * s);
                        w * self.area(r, h) * (b - a) * 6.0 * s * (1.0 - s)
                    })
                    .sum::<f64>()
                    * step
                    / 3.0
            })
            .sum()
    }

    /// Both edges rounded by `r`, asked in either order, with proofs and sampled: clean, and the
    /// volume above.
    fn rounded(&self, r: [f64; 2]) {
        let body = self.body();
        let half = self.long / 2.0;
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        let ask = |x: f64, y: f64, r: f64| BlendAsk {
            edges: vec![edge_at(&body, Point3::new(x, y, 0.0))],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let asks = [ask(half, 0.0, r[0]), ask(half * c, half * s, r[1])];
        let swapped = [asks[1].clone(), asks[0].clone()];
        let want = self.volume(r);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for asks in [&asks, &swapped] {
                let what = format!(
                    "{} {:?} {} {r:?} {proofs:?}",
                    self.turn, self.lean, self.long
                );
                let (doc, mut scratch) = (Document::default(), Scratch::new());
                let mut settings = Settings::new();
                settings.proofs = proofs;
                let stop = scx_num::budget::Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = blend(&body, asks, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .done
                    .body;
                sound(&got);
                // the seam is a fitted curve, off by a share of the radius at most
                let off = vol(&got) - want;
                let big = r[0].max(r[1]);
                let slack = 1e-11 * want + 1e-6 * big * big;
                assert!(off.abs() <= slack, "{what}: {off:e} off {want}");
            }
        }
    }
}

/// The radii whose feet stand `w` apart on walls that lean so.
fn by_width(w: f64, lean: [f64; 2]) -> [f64; 2] {
    lean.map(|l| w / (2.0 * fmath::cos(FRAC_PI_4 + l / 2.0)))
}

#[test]
fn small_unlike_rounds_build_at_every_turn_between_walls_leaning_unlike() {
    for turn in [30.0_f64, 60.0, 90.0, 120.0, 150.0] {
        for lean in [[-20.0_f64, 0.0], [-20.0, 20.0], [30.0, 10.0]] {
            let lean = lean.map(f64::to_radians);
            let part = Part {
                turn: turn.to_radians(),
                lean,
                long: 30.0,
            };
            part.rounded(by_width(0.1, lean));
        }
    }
}

#[test]
fn an_ordinary_unlike_pair_builds_on_long_edges() {
    for (turn, lean) in [(90.0_f64, [-20.0_f64, 0.0]), (64.0, [24.0, -12.0])] {
        let lean = lean.map(f64::to_radians);
        let part = Part {
            turn: turn.to_radians(),
            lean,
            long: 600.0,
        };
        part.rounded(by_width(2.0, lean));
    }
}
