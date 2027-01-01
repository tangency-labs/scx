// Written for solidcorex. Apache-2.0.
//! The mouth of a hole in a wall that is one closed spline, rounded where the mouth runs over the
//! wall's seam, with the hole's own seam in many places (issue 3391). The solid doesn't depend on
//! where either seam lies.
//!
//! The outline is the closed spline through 36 points, one every 10 degrees, at the distance
//! `16 + lobes cos 3a` from the axis, z 0 to 36. A hole goes from the axis out along +x at z 18, or
//! right through. Its mouth is rounded by 1.7.
//!
//! The first edge of the mouth was traced by proof, the others, across the wall's seam, by samples.
//! The round's net took the wall for one polynomial piece from the last joint of the first edge on. It
//! left its rails by up to 0.49: refused (`SeamUndecided`, `Loop`, `Weight`), or, with the hole's
//! seam 10 degrees from the wall's, built with too little volume: by 1.19 on a circle, by 41.5 on the
//! lobes.
//!
//! **The truth** ([`Outline::left`]), with no kernel: along x, the round takes what lies between the
//! wall and the ball rolled round the mouth. Both are integrated over the mouth's shadow on the yz
//! plane, from the ball's feet and centres.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath::{hypot, sin_cos};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::sc::{SEAM_ANGLE, cut, frame, mm, union, vol, with_cx};

const HIGH: f64 = 36.0;
const LEVEL: f64 = 18.0;
const ROUND: f64 = 1.7;
/// How far a hole or a peg runs from the post's axis.
const LONG: f64 = 32.0;

/// The outline's cubics, the first from the point at `start` times 10 degrees.
struct Outline {
    cubics: Vec<[Point2; 4]>,
    start: i32,
}

/// A hole of radius `r` along x, its axis at `y`, its seam at `seam` degrees from +z toward +y; or,
/// where `peg`, a peg there in its place, [`LONG`] from the post's axis.
#[derive(Clone, Copy)]
struct Hole {
    r: f64,
    y: f64,
    through: bool,
    peg: bool,
    seam: f64,
}

impl Outline {
    fn new(lobes: f64, start: i32) -> Self {
        let points: Vec<Point2> = (0..=36)
            .map(|k| {
                let a = f64::from((k + start).rem_euclid(36) * 10).to_radians();
                let (s, c) = sin_cos(a);
                let r = 16.0 + lobes * scx_num::fmath::cos(3.0 * a);
                Point2::new(r * c, r * s)
            })
            .collect();
        Self {
            cubics: fit_beziers(&points, Closure::Closed).unwrap(),
            start,
        }
    }

    /// The point at `w`, 10 degrees a unit from +x, and the unit normal out of the post.
    fn at(&self, w: f64) -> ([f64; 2], [f64; 2]) {
        let k = w.floor();
        let (u, i) = (w - k, (k as i32 - self.start).rem_euclid(36));
        let [a, b, c, d] = self.cubics[i as usize].map(|p| [p.x, p.y]);
        let v = 1.0 - u;
        let p = [0, 1]
            .map(|j| v * v * (v * a[j] + 3.0 * u * b[j]) + u * u * (3.0 * v * c[j] + u * d[j]));
        let t = [0, 1]
            .map(|j| v * v * (b[j] - a[j]) + 2.0 * u * v * (c[j] - b[j]) + u * u * (d[j] - c[j]));
        let l = hypot(t[0], t[1]);
        (p, [t[1] / l, -t[0] / l])
    }

    /// The post of one closed spline wall.
    fn post(&self) -> Brep {
        let outline: Vec<Segment> = (self.cubics.iter())
            .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d))
            .collect();
        let joins = vec![vec![true; outline.len()]];
        with_cx(|cx| {
            let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
            let span = scx_make::Span::new(mm(0.0), mm(HIGH));
            scx_make::extrude_joined(&region, &joins, &Frame::WORLD, span, cx)
                .unwrap()
                .body
        })
    }

    /// The post's volume. The area of a cubic by the shoelace of its points and what it bulges.
    fn whole(&self) -> f64 {
        let area = |[a, b, c, d]: [Point2; 4]| {
            let x = |p: Point2, q: Point2| p.x * q.y - p.y * q.x;
            (6.0 * x(a, b)
                + 3.0 * x(a, c)
                + x(a, d)
                + 3.0 * x(b, c)
                + 3.0 * x(b, d)
                + 6.0 * x(c, d))
                / 20.0
        };
        HIGH * self.cubics.iter().map(|&c| area(c)).sum::<f64>()
    }

    /// What the hole and its round take on the side `way` (1 toward +x, -1 toward -x).
    ///
    /// The ball's centre is `ROUND` inside the wall and `r + ROUND` from the hole's axis. Over the
    /// shadow of its feet on the wall, the post's length along x goes; over the shadow of the
    /// round, the ball's own comes back. At a peg's foot the ball is outside the wall, and what this
    /// gives is the post's part under the peg and its round.
    fn taken(&self, hole: Hole, way: f64) -> f64 {
        const STEPS: usize = 1800;
        const PARTS: u32 = 128;
        let far = hole.r + ROUND;
        // the ball inside the wall, or outside it
        let side = if hole.peg { -1.0 } else { 1.0 };
        // the outline seen from this side: turned by a half for -x, `y` runs up with `w` on both
        let seen = |w: f64| {
            let (p, n) = self.at(if way > 0.0 { w } else { w + 18.0 });
            (p.map(|x| x * way), n.map(|x| x * way))
        };
        let step = core::f64::consts::TAU / STEPS as f64;
        let mut feet = Vec::with_capacity(STEPS);
        let mut centres = Vec::with_capacity(STEPS);
        let mut ways = Vec::with_capacity(STEPS);
        for k in 0..STEPS {
            let (s, c) = sin_cos(k as f64 * step);
            let y = way * hole.y + far * c;
            let (mut lo, mut hi) = (-7.0, 7.0);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                let (p, n) = seen(mid);
                if p[1] - side * ROUND * n[1] < y {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let (p, n) = seen(0.5 * (lo + hi));
            feet.push(Vec3::new(p[0], p[1], far * s));
            centres.push(Vec3::new(p[0] - side * ROUND * n[0], y, far * s));
            ways.push([Vec3::new(n[0], n[1], 0.0) * side, Vec3::new(0.0, -c, -s)]);
        }
        // by the step round the mouth, over five of them
        let rate = |of: &[Vec3], k: usize| {
            let at = |d: usize| of[(k + STEPS + d - 2) % STEPS];
            ((at(3) - at(1)) * 8.0 - (at(4) - at(0))) * (1.0 / 12.0)
        };
        let speeds: Vec<Vec3> = (0..STEPS).map(|k| rate(&centres, k)).collect();
        let along: Vec<Vec3> = speeds.iter().map(|v| *v * (1.0 / v.length())).collect();
        let (mut wall, mut ball) = (0.0, 0.0);
        for k in 0..STEPS {
            wall -= feet[k].x * feet[k].z * rate(&feet, k).y;
            let ([a, b], turns) = (ways[k], rate(&along, k));
            let cos = a.dot(b);
            let c = (b - a * cos) * (1.0 / (1.0 - cos * cos).sqrt());
            let wide = scx_num::fmath::acos(cos);
            let part = wide / f64::from(3 * PARTS);
            // the ball's section from the wall to the hole, by Simpson's rule
            for i in 0..=PARTS {
                let weight = if i % PARTS == 0 {
                    1.0
                } else {
                    f64::from(2 + 2 * (i % 2))
                };
                let (s, co) = sin_cos(wide * f64::from(i) / f64::from(PARTS));
                let d = a * co + c * s;
                let area = ROUND * (speeds[k].length() - ROUND * d.dot(turns)) * part;
                ball += weight * area * d.x * (centres[k].x + ROUND * d.x);
            }
        }
        wall - side * ball
    }

    /// The volume of the post less the hole and its rounds, or with the peg and its round.
    fn left(&self, hole: Hole) -> f64 {
        let back = if hole.through {
            self.taken(hole, -1.0)
        } else {
            0.0
        };
        let peg = if hole.peg {
            core::f64::consts::PI * hole.r * hole.r * LONG
        } else {
            0.0
        };
        self.whole() - self.taken(hole, 1.0) - back + peg
    }
}

/// `post` less `hole`, or with its peg, and the edges of its mouths.
fn holed(post: &Brep, hole: Hole) -> (Brep, Vec<EdgeId>) {
    let (s, c) = sin_cos(hole.seam.to_radians());
    let (from, long) = if hole.through {
        (-LONG, 2.0 * LONG)
    } else {
        (0.0, LONG)
    };
    let on = frame([from, hole.y, LEVEL], [1.0, 0.0, 0.0], [0.0, s, c]);
    let tool = with_cx(|cx| {
        scx_make::cylinder(&on, mm(hole.r), mm(long), cx)
            .unwrap()
            .body
    });
    let body = if hole.peg {
        union(post, &tool)
    } else {
        cut(post, &tool)
    };
    let mouth = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        faces[0] != faces[1]
            && [0.0, 0.3, 0.6, 1.0].iter().all(|&u| {
                let p = curve.point(interval.evaluate(u));
                p.x.abs() > 1.0
                    && p.x < LONG - 1.0
                    && (hypot(p.y - hole.y, p.z - LEVEL) - hole.r).abs() < 1e-5
            })
    };
    let edges = body.edges().filter(mouth).map(scx_brep::Edge::id).collect();
    (body, edges)
}

/// The mouths of `hole` rounded, in both modes, with its seam at each of `seams`.
fn rounds(outline: &Outline, hole: Hole, seams: &[f64], decided: bool) {
    let post = outline.post();
    let want = outline.left(hole);
    for &seam in seams {
        let (body, edges) = holed(&post, Hole { seam, ..hole });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("wall from {}, seam at {seam}, {proofs:?}", outline.start);
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(ROUND)),
                section: Section::Circle,
            };
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend_with(&body, &[ask], &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{tag}: {e}"))
                .done
                .body;
            let v = vol(&got);
            assert!((v - want).abs() < 1e-9 * want, "{tag}: {v}, not {want}");
            let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
            assert!(
                report.list.is_empty() && report.class == Class::Solid,
                "{tag}: {report:?}"
            );
            assert!(!decided || report.undecided.is_empty(), "{tag}: {report:?}");
        }
    }
}

const HOLE: Hole = Hole {
    r: 5.0,
    y: 0.0,
    through: false,
    peg: false,
    seam: 0.0,
};

/// The quadrature gives the values the issue states, worked out apart from it.
#[test]
fn the_truth_is_the_issue_s() {
    let six = Hole {
        r: 6.0,
        through: true,
        ..HOLE
    };
    for (lobes, hole, want) in [
        (2.0, HOLE, 27_731.569_212),
        (0.0, HOLE, 27_675.373_032),
        (2.0, six, 25_496.907_825),
    ] {
        let got = Outline::new(lobes, 0).left(hole);
        assert!((got - want).abs() < 2e-6, "{lobes}: {got}, not {want}");
    }
}

/// On a circle drawn as a closed spline, all round: at 0 and 180 the hole's seam meets the wall's.
#[test]
fn a_mouth_on_a_round_post_is_rounded_with_the_hole_s_seam_anywhere() {
    let seams = [
        0.0, 10.0, 15.0, 45.0, 90.0, 135.0, 165.0, 170.0, 180.0, 190.0, 225.0, 270.0, 315.0, 350.0,
    ];
    rounds(&Outline::new(0.0, 0), HOLE, &seams, true);
}

/// On three lobes, where the wall's knot lines are no formality.
#[test]
fn a_mouth_on_a_lobed_post_is_rounded_with_the_hole_s_seam_anywhere() {
    // (0.9.0 gave 41.5 too little at 15 and 165, with two faults and no error)
    let seams = [
        0.0, 10.0, 15.0, 45.0, 90.0, 165.0, 170.0, 180.0, 225.0, 270.0,
    ];
    rounds(&Outline::new(2.0, 0), HOLE, &seams, false);
}

/// The hole of 6 right through, both its mouths in one ask.
#[test]
fn both_mouths_of_a_hole_right_through_are_rounded() {
    let hole = Hole {
        r: 6.0,
        through: true,
        ..HOLE
    };
    let seams = [0.0, 20.0, 45.0, 90.0, 180.0, 270.0];
    rounds(&Outline::new(2.0, 0), hole, &seams, false);
}

/// The wall's seam off the middle of the mouth, by turning the outline's start or by moving the hole.
#[test]
fn a_mouth_is_rounded_with_the_wall_s_seam_off_its_middle() {
    for start in [-1, 1] {
        rounds(&Outline::new(2.0, start), HOLE, &[45.0, 90.0, 200.0], false);
    }
    let aside = Hole { y: 4.5, ..HOLE };
    rounds(&Outline::new(2.0, 0), aside, &[0.0, 90.0, 225.0], false);
}

/// The seam where `SolidCraft` puts a cylinder's: no round angle from the wall's.
#[test]
fn a_mouth_is_rounded_with_the_hole_s_seam_where_solidcraft_puts_it() {
    let seam = SEAM_ANGLE.to_degrees();
    rounds(&Outline::new(0.0, 0), HOLE, &[seam], true);
    rounds(&Outline::new(2.0, 0), HOLE, &[seam], false);
}

/// The foot of a peg on the wall, where the ball rolls outside it: the same joined trace.
#[test]
fn a_peg_s_foot_is_rounded_with_the_peg_s_seam_anywhere() {
    let peg = Hole { peg: true, ..HOLE };
    let seams = [10.0, SEAM_ANGLE.to_degrees(), 90.0, 180.0];
    rounds(&Outline::new(0.0, 0), peg, &seams, true);
    rounds(&Outline::new(2.0, 0), peg, &seams, false);
}
