// Written for solidcorex. Apache-2.0.
//! PF12978: a blade whose outline is one spline from a corner back to it, joined to a hub, cut from it
//! and intersected with it.
//!
//! The blade's wall is one net that closes on itself at that corner, so its seam is a sharp crease. Where
//! the two sides of it part by a quarter turn or more, the walk round the section's vertex on it, seen
//! along the normal of one side, took the edges in the wrong order: "the imprint's walk lost its way" or
//! "the pcurve writer refused a traced loop", by the size.
//!
//! The volumes are integrals over the outline by Green's theorem, with no kernel in them.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{asin, atan2, cos, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};

/// The hub's radius (a cone's at half its height), and half its height.
const R: f64 = 20.0;
const HALF: f64 = 70.0;
/// Where the blade ends, along itself from the hub's axis.
const END: f64 = 60.0;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Hub {
    Cylinder,
    /// The cylinder as a net.
    Net,
    Cone,
    Ball,
}

/// An oval blade: `points` of the oval of half axes `half`, the first `from` steps round from the oval's
/// end; the spline through them has its corner there. It starts at `start` along itself and leans by
/// `lean` out of the plane square to the hub's axis.
#[derive(Clone, Copy, Debug)]
struct Blade {
    half: [f64; 2],
    points: u32,
    from: f64,
    start: f64,
    lean: f64,
}

const fn blade(half: [f64; 2], points: u32) -> Blade {
    Blade {
        half,
        points,
        from: 0.0,
        start: 0.0,
        lean: 0.0,
    }
}

/// Refused on 0.7.1: the first two, "lost its way"; the rest, "refused a traced loop".
const THIN: [Blade; 4] = [
    blade([8.0, 2.4], 8),
    blade([13.0, 3.9], 8),
    blade([4.0, 1.2], 8),
    blade([11.0, 1.1], 12),
];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The hub, its seam `seam` round from x towards y.
fn hub(kind: Hub, seam: f64) -> Brep {
    let x = Vec3::new(cos(seam), sin(seam), 0.0);
    let foot = Frame::new(Point3::new(0.0, 0.0, -HALF), Vec3::Z, x).unwrap();
    let high = mm(2.0 * HALF);
    with(Proofs::Prove, |cx| match kind {
        Hub::Cylinder => scx_make::cylinder(&foot, mm(R), high, cx).unwrap().body,
        Hub::Net => {
            let body = scx_make::cylinder(&foot, mm(R), high, cx).unwrap().body;
            let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap();
            assert!(twin.kept.is_empty(), "{:?}", twin.kept);
            twin.body
        }
        Hub::Cone => {
            let radii = [1.2, 0.8].map(|k| mm(k * R));
            scx_make::cone(&foot, radii, high, cx).unwrap().body
        }
        Hub::Ball => {
            let middle = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
            scx_make::sphere(&middle, mm(R), cx).unwrap().body
        }
    })
}

impl Blade {
    /// The outline's cubics, counter-clockwise, the first point along y and the second across it.
    fn outline(self) -> Vec<[Point2; 4]> {
        let n = self.points;
        let points: Vec<Point2> = (0..=n)
            .map(|i| {
                let t = 2.0 * PI * (f64::from(i % n) + self.from) / f64::from(n);
                Point2::new(self.half[0] * cos(t), self.half[1] * sin(t))
            })
            .collect();
        fit_beziers(&points, Closure::Open).unwrap()
    }

    fn body(self) -> Brep {
        let segments: Vec<Segment> = self
            .outline()
            .iter()
            .map(|b| Segment::cubic(b[0], b[1], b[2], b[3]))
            .collect();
        let joins = vec![(0..segments.len()).map(|i| i > 0).collect::<Vec<bool>>()];
        let region = Region::new(segments, vec![], Document::default().resolution()).unwrap();
        let along = Vec3::new(cos(self.lean), 0.0, sin(self.lean));
        let frame = Frame::new(Point3::ORIGIN, along, Vec3::Y).unwrap();
        let span = scx_make::Span::new(mm(self.start), mm(END));
        with(Proofs::Prove, |cx| {
            scx_make::extrude_joined(&region, &joins, &frame, span, cx)
                .unwrap()
                .body
        })
    }

    /// The integral over the outline of what has the primitive `g` in the first coordinate.
    fn over(self, g: impl Fn(f64, f64) -> f64) -> f64 {
        const AT: [f64; 3] = [-0.774_596_669_241_483_4, 0.0, 0.774_596_669_241_483_4];
        const BY: [f64; 3] = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];
        let n = 1000;
        let half = 0.5 / f64::from(n);
        let mut sum = 0.0;
        for b in self.outline() {
            for i in 0..n {
                for (x, w) in AT.iter().zip(BY) {
                    let t = (2.0 * f64::from(i) + 1.0 + x) * half;
                    let s = 1.0 - t;
                    let on = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
                    let of = |c: fn(&Point2) -> f64| -> f64 {
                        on.iter().zip(&b).map(|(k, p)| k * c(p)).sum()
                    };
                    let rise = [3.0 * s * s, 6.0 * s * t, 3.0 * t * t];
                    let dv: f64 = rise
                        .iter()
                        .zip(b.windows(2))
                        .map(|(k, p)| k * (p[1].y - p[0].y))
                        .sum();
                    sum += w * half * g(of(|p| p.x), of(|p| p.y)) * dv;
                }
            }
        }
        sum
    }

    /// The volumes of the hub, the blade and what they share. Level, the blade meets the hub's section at
    /// each height `v`, a circle; leaning, only a cylinder's volume is asked.
    fn volumes(self, kind: Hub) -> [f64; 3] {
        let radius = |v: f64| match kind {
            Hub::Cylinder | Hub::Net => R,
            Hub::Cone => R * (1.0 - 0.2 * v / HALF),
            Hub::Ball => (R * R - v * v).sqrt(),
        };
        let whole = match kind {
            Hub::Cylinder | Hub::Net => PI * R * R * 2.0 * HALF,
            Hub::Cone => PI * 2.0 * HALF / 3.0 * R * R * (1.44 + 0.96 + 0.64),
            Hub::Ball => 4.0 / 3.0 * PI * R * R * R,
        };
        let area = self.over(|u, _| u);
        let out = self.over(|u, v| {
            let r = radius(v);
            0.5 * (u * (r * r - u * u).sqrt() + r * r * asin(u / r))
        }) / cos(self.lean);
        let shared = if self.start < -R {
            2.0 * out
        } else {
            out + self.over(|u, v| u * v) * tan(self.lean) - self.start * area
        };
        [whole, area * (END - self.start), shared]
    }

    /// Where the hub's seam lies under the blade's corner at the blade's middle height.
    fn corner(self) -> f64 {
        let t = 2.0 * PI * self.from / f64::from(self.points);
        asin(self.half[0] * cos(t) / R)
    }
}

/// Join, cut and common part build with a clean full check and the integrals' volumes.
#[track_caller]
fn builds(kind: Hub, seam: f64, blade: Blade, proofs: Proofs) {
    let (hub, body) = (hub(kind, seam), blade.body());
    let [whole, tool, shared] = blade.volumes(kind);
    for (op, want) in [
        (BooleanOp::Union, whole + tool - shared),
        (BooleanOp::Subtract, whole - shared),
        (BooleanOp::Intersect, shared),
    ] {
        let tag = format!("{kind:?}, seam {seam}, {blade:?}, {op:?}, {proofs:?}");
        let made = with(proofs, |cx| boolean(&hub, &body, op, cx))
            .unwrap_or_else(|e| panic!("{tag}: {e}"))
            .body;
        let found = with(Proofs::Prove, |cx| {
            scx_check::check(&made, cx, scx_check::Scope::Full)
        })
        .unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{tag}: {found:?}"
        );
        let got = scx_mass::volume(
            &made,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{tag}: {got}, not {want}"
        );
    }
}

#[test]
fn a_thin_blade_joins_a_round_hub() {
    for blade in THIN {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            builds(Hub::Cylinder, PI, blade, proofs);
        }
    }
}

/// The corner at the oval's other end and on its two flat sides, and the hub's seam under the corner, a
/// hair beside it and under the blade's middle.
#[test]
fn the_corner_and_the_hubs_seam_lie_anywhere() {
    let thin = THIN[0];
    for quarter in 1..4 {
        let from = f64::from(quarter * thin.points) / 4.0;
        builds(Hub::Cylinder, PI, Blade { from, ..thin }, Proofs::Sample);
    }
    for seam in [thin.corner(), thin.corner() + 5e-5, 0.0] {
        builds(Hub::Cylinder, seam, thin, Proofs::Sample);
    }
}

#[test]
fn a_thin_blade_leans_and_goes_through() {
    let thin = THIN[0];
    let seam = atan2(1.0, -1.0);
    let lean = PI / 6.0;
    builds(Hub::Cylinder, seam, Blade { lean, ..thin }, Proofs::Sample);
    for start in [-45.0, 2.0] {
        builds(Hub::Cylinder, seam, Blade { start, ..thin }, Proofs::Sample);
    }
}

#[test]
fn a_thin_blade_joins_a_cone_a_ball_and_a_net() {
    for kind in [Hub::Cone, Hub::Ball, Hub::Net] {
        for blade in [THIN[0], THIN[3]] {
            builds(kind, PI, blade, Proofs::Sample);
        }
    }
}
