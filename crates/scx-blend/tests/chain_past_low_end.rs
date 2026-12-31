// Written for solidcorex. Apache-2.0.
//! Rows `PF12152` and `PF12078`: rounds along several edges in one request, the last of which ends
//! on a face lower than the round is deep.
//!
//! **A notch's rim** (`PF12152`). A block with a notch in its back, the notch's three walls leaning
//! out by a draft and its two upright inside corners rounded, so that the rim's corners are arcs of
//! ellipses. The block's top is bevelled along the back. A round of the whole rim ends on the bevel
//! at both sides, and where it is deeper than the bevel it goes on over the back face below.
//!
//! **A chain onto a low end** (`PF12078`). A plate with one corner cut at 45 degrees, the cut's front
//! edge rounded, and the side the cut runs onto cut away from below, so that only a low strip of it is
//! left. A round of the top's front edge, the rounded corner and the cut ends on that strip, and
//! where it is deeper than the strip it goes on over the slant below.
//!
//! In both the round keeps its section to the part's end, so the volumes are integrals over that
//! section, worked here from the sizes alone ([`rim_volume`], [`plate_volume`]). A round larger than
//! the corner's radius has no such integral; its body is that of the plate rounded first and cut
//! from below afterwards.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_4, FRAC_PI_8};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, InsertError, Size, blend_step, blend_with,
};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::Scope;
use scx_make::{Span, extrude, polyhedron};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose middle is nearest `p`.
fn near(b: &Brep, p: Point3) -> EdgeId {
    let far = |e: &scx_brep::Edge<'_>| e.middle().map_or(f64::INFINITY, |m| m.distance(p));
    let e = b.edges().min_by(|x, y| far(x).total_cmp(&far(y))).unwrap();
    assert!(far(&e) < 0.5, "no edge near {p:?}");
    e.id()
}

fn asked(b: &Brep, picks: &[Point3], size: Size) -> BlendAsk {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    BlendAsk {
        edges: picks.iter().map(|p| near(b, *p)).collect(),
        size,
        section,
    }
}

fn blended(b: &Brep, picks: &[Point3], size: Size, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = asked(b, picks, size);
    within(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx)
    })
    .map(|m| m.done.body)
}

/// `b` rounded at `r` along `picks`: clean under a full check, of volume `want` to `off`.
fn rounds(b: &Brep, picks: &[Point3], r: f64, want: f64, off: f64, proofs: Proofs) -> Brep {
    let out = blended(b, picks, Size::Radius(mm(r)), proofs)
        .unwrap_or_else(|e| panic!("{r} under {proofs:?}: {e}"));
    let full = within(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{r} under {proofs:?}: {full:?}");
    let got = vol(&out);
    assert!(
        (got - want).abs() <= off,
        "{r} under {proofs:?}: {got}, not {want}"
    );
    out
}

/// `int_a^b f`, five-point Gauss on `n` pieces.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    const X: [f64; 3] = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664];
    const W: [f64; 3] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let m = a + h * (f64::from(i) + 0.5);
            let at = |x: f64| f(m + x * h / 2.0);
            let pairs = W[1] * (at(X[1]) + at(-X[1])) + W[2] * (at(X[2]) + at(-X[2]));
            (W[0] * at(0.0) + pairs) * h / 2.0
        })
        .sum()
}

/// `int f(w) dw` over the depths `0..deep` of a round of radius `r`, by the angle `w = r - r cos t`,
/// with a break at the depth `at`.
fn over_depth(f: impl Fn(f64) -> f64, r: f64, deep: f64, at: f64) -> f64 {
    let angle = |w: f64| fmath::acos((1.0 - w / r).clamp(-1.0, 1.0));
    let g = |t: f64| f(r * (1.0 - fmath::cos(t))) * r * fmath::sin(t);
    let [k, end] = [angle(at.min(deep)), angle(deep)];
    gauss(g, 0.0, k, 40) + gauss(g, k, end, 40)
}

// ---- a notch's rim

/// The block `140 x 90 x 50`, the notch from `x = 45` to `95` and `y = 55` to the back at `z = 0`, its
/// walls leaning out by `lean` degrees, its inside corners rounded `corner`, and the top bevelled
/// along the back: `run` in, `drop` down.
#[derive(Debug, Clone, Copy)]
struct Notch {
    lean: f64,
    corner: f64,
    run: f64,
    drop: f64,
}

const LONG: f64 = 140.0;
const BACK: f64 = 90.0;
const TOP: f64 = 50.0;
const NOTCH: Notch = Notch {
    lean: 3.0,
    corner: 12.0,
    run: 9.0,
    drop: 3.25,
};

impl Notch {
    fn slope(self) -> f64 {
        let a = self.lean.to_radians();
        fmath::sin(a) / fmath::cos(a)
    }

    /// The leaning corner's round: its unit normals run from one wall's to the other's.
    fn normal(self, q: f64) -> Vec3 {
        let a = self.lean.to_radians();
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let (nx, ny) = (Vec3::new(c, 0.0, s), Vec3::new(0.0, c, s));
        let across = ny - nx * nx.dot(ny);
        nx * fmath::cos(q) + across * (fmath::sin(q) / across.length())
    }

    fn turn(self) -> f64 {
        fmath::acos(self.normal(0.0).dot(Vec3::new(
            0.0,
            fmath::cos(self.lean.to_radians()),
            fmath::sin(self.lean.to_radians()),
        )))
    }

    /// Its axis at height `z`, in from where the two walls meet at `z = 0`, the same along `x` and `y`.
    fn axis(self, z: f64) -> f64 {
        self.corner / fmath::cos(self.lean.to_radians()) - z * self.slope()
    }

    /// The point at height `z` on the cylinder of radius `rho` about that axis, of normal `q`.
    fn on(self, q: f64, z: f64, rho: f64) -> [f64; 2] {
        let n = self.normal(q);
        let a = self.axis(z + rho * n.z);
        [a - rho * n.x, a - rho * n.y]
    }

    fn body(self) -> Brep {
        let out = |z: f64| z * self.slope();
        let level = |z: f64, y: f64| {
            let d = out(z);
            [
                Point3::new(0.0, 0.0, z),
                Point3::new(LONG, 0.0, z),
                Point3::new(LONG, y, z),
                Point3::new(95.0 + d, y, z),
                Point3::new(95.0 + d, 55.0 - d, z),
                Point3::new(45.0 - d, 55.0 - d, z),
                Point3::new(45.0 - d, y, z),
                Point3::new(0.0, y, z),
            ]
        };
        let mut at = level(0.0, BACK).to_vec();
        at.extend(level(TOP, BACK - self.run));
        let mid = level(TOP - self.drop, BACK);
        at.extend([mid[2], mid[3], mid[6], mid[7]]);
        let rings: [&[usize]; 12] = [
            &[7, 6, 5, 4, 3, 2, 1, 0],
            &[8, 9, 10, 11, 12, 13, 14, 15],
            &[0, 1, 9, 8],
            &[1, 2, 16, 10, 9],
            &[2, 3, 17, 16],
            &[16, 17, 11, 10],
            &[3, 4, 12, 11, 17],
            &[4, 5, 13, 12],
            &[5, 6, 18, 14, 13],
            &[6, 7, 19, 18],
            &[18, 19, 15, 14],
            &[7, 0, 8, 15, 19],
        ];
        let doc = Document::default();
        let block = polyhedron(&at, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let d = out(TOP / 2.0);
        let uprights = [
            Point3::new(45.0 - d, 55.0 - d, TOP / 2.0),
            Point3::new(95.0 + d, 55.0 - d, TOP / 2.0),
        ];
        blended(
            &block,
            &uprights,
            Size::Radius(mm(self.corner)),
            Proofs::Prove,
        )
        .unwrap()
    }

    /// The middles of the rim's five edges, from the left side round to the right.
    fn rim(self) -> [Point3; 5] {
        let d = TOP * self.slope();
        let c = self.on(self.turn() / 2.0, TOP, self.corner)[0];
        let start = 55.0 + self.on(0.0, TOP, self.corner)[1];
        let half = f64::midpoint(start, BACK - self.run);
        [
            Point3::new(45.0 - d, half, TOP),
            Point3::new(45.0 + c, 55.0 + c, TOP),
            Point3::new(70.0, 55.0 - d, TOP),
            Point3::new(95.0 - c, 55.0 + c, TOP),
            Point3::new(95.0 + d, half, TOP),
        ]
    }

    /// What a round of radius `r` takes along the whole rim.
    ///
    /// Beside a straight wall its section is the same all along: at the depth `w` it is `wide(w)` across,
    /// from the leaning wall to the ball's arc, down to the ball's foot `r (1 - sin lean)`. Along the back it
    /// runs between the corners, along each side to the bevel's plane, `run (1 - w / drop)` short of the back
    /// face, or to that face where `w` is deeper than the bevel. At a corner the ball's centre runs on the
    /// ellipse the round's cylinder, grown by `r`, cuts at the height `TOP - r`. In the upright plane across that
    /// path, what is taken lies between the ball and the notch, and a piece `s` out from the path is
    /// carried `1 - s k` as far as the centre, `k` the path's curvature.
    fn taken(self, r: f64) -> f64 {
        let a = self.lean.to_radians();
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let arc = |w: f64| (r * r - (r - w) * (r - w)).max(0.0).sqrt();
        let wide = |w: f64| r * (1.0 - sin) / cos - arc(w) + w * self.slope();
        let deep = r * (1.0 - sin);
        let (high, grown) = (TOP - r, self.corner + r);
        let begin = self.on(0.0, high, grown)[1];
        let side = |w: f64| BACK - (self.run * (1.0 - w / self.drop)).max(0.0) - 55.0 - begin;
        let straight = over_depth(
            |w| wide(w) * (50.0 - 2.0 * begin + 2.0 * side(w)),
            r,
            deep,
            self.drop,
        );
        // the level direction out of the material at `q`
        let level = |q: f64| {
            let n = self.normal(q);
            let l = (n.x * n.x + n.y * n.y).sqrt();
            [n.x / l, n.y / l]
        };
        let axis = Vec3::new(-self.slope(), -self.slope(), 1.0);
        let axis = axis / axis.length();
        // how far from `c` along `m` the corner's cylinder is, at the height `z`
        let round = |c: [f64; 2], m: [f64; 2], z: f64| {
            let o = self.axis(z);
            let square = |v: Vec3| v - axis * v.dot(axis);
            let p = square(Vec3::new(c[0] - o, c[1] - o, 0.0));
            let v = square(Vec3::new(m[0], m[1], 0.0));
            let (aa, b, c) = (v.dot(v), p.dot(v), p.dot(p) - self.corner * self.corner);
            (-b - (b * b - aa * c).sqrt()) / aa
        };
        // and how far the notch is: past the line where the cylinder touches a wall, that wall
        let touch = |z: f64| self.on(0.0, z, self.corner)[1];
        let reach = |c: [f64; 2], m: [f64; 2], z: f64| {
            let wall = |k: usize| {
                let s = (-z * self.slope() - c[k]) / m[k];
                (m[k] > 1e-9 && c[1 - k] + s * m[1 - k] >= touch(z)).then_some(s)
            };
            wall(0)
                .or_else(|| wall(1))
                .unwrap_or_else(|| round(c, m, z))
        };
        // the corner's cylinder leans, so lower down it touches the wall past the corner's end
        let beside = |t: f64| {
            let z = TOP - r * (1.0 - fmath::cos(t));
            let x = self.on(0.0, high, grown)[0];
            let over = |y: f64| round([x, y], [1.0, 0.0], z) + z * self.slope() + x;
            let extra = gauss(over, begin, touch(z).max(begin), 3);
            extra * r * fmath::sin(t)
        };
        let beside = gauss(beside, 0.0, fmath::acos(sin), 200);
        let h = 1e-5;
        let bend = |q: f64| {
            let [c0, c, c1] = [q - h, q, q + h].map(|q| self.on(q, high, grown));
            let [m0, m, m1] = [q - h, q, q + h].map(level);
            let step = |a: [f64; 2], b: [f64; 2]| {
                let d = [b[0] - a[0], b[1] - a[1]];
                (d[0] * d[0] + d[1] * d[1]).sqrt() / (2.0 * h)
            };
            let (along, turned) = (step(c0, c1), step(m0, m1));
            let section = |t: f64| {
                let w = r * (1.0 - fmath::cos(t));
                let (near, far) = (r * fmath::sin(t), reach(c, m, TOP - w));
                ((far - near) * along - (far * far - near * near) / 2.0 * turned)
                    * r
                    * fmath::sin(t)
            };
            gauss(section, 0.0, fmath::acos(self.normal(q).z), 40)
        };
        straight + 2.0 * (beside + gauss(bend, 0.0, self.turn(), 40))
    }
}

/// The volume of `n`'s part with a round of radius `r` along the whole rim.
fn rim_volume(n: Notch, r: f64) -> f64 {
    vol(&n.body()) - n.taken(r)
}

/// Rounds shallower and deeper than the bevel, the draft, the corner and the bevel each changed. A round
/// deeper than the bevel was refused (`blend_unrolled`).
#[test]
fn a_leaning_notchs_rim_is_rounded_past_the_bevel_behind_it() {
    let bends = [
        NOTCH,
        Notch { lean: 1.0, ..NOTCH },
        Notch { lean: 8.0, ..NOTCH },
        Notch {
            corner: 7.0,
            ..NOTCH
        },
        Notch {
            run: 3.0,
            drop: 3.0,
            ..NOTCH
        },
    ];
    for n in bends {
        let body = n.body();
        for r in [2.5, 4.0, 5.5] {
            rounds(&body, &n.rim(), r, rim_volume(n, r), 1e-3, Proofs::Sample);
        }
    }
}

/// The answer does not depend on the order of the picks, nor on the proofs.
#[test]
fn a_leaning_notchs_rim_is_one_blend_in_any_order() {
    let (body, want) = (NOTCH.body(), rim_volume(NOTCH, 4.0));
    let mut picks = NOTCH.rim();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        rounds(&body, &picks, 4.0, want, 1e-3, proofs);
        picks.reverse();
        rounds(&body, &picks, 4.0, want, 1e-3, proofs);
        picks.rotate_left(2);
        rounds(&body, &picks, 4.0, want, 1e-3, proofs);
    }
}

// ---- a chain onto a low end

const X: f64 = 70.0;
const Y: f64 = 50.0;
const Z: f64 = 18.0;
/// The corner's cut, back along the front and the side.
const CUT: f64 = 16.0;
/// How much of the side is cut away from below; `Z - LOW` is left.
const LOW: f64 = 14.0;

/// The plate, its cut's front edge rounded `corner`; `low` with the side cut away from below.
fn plate(corner: f64, low: bool) -> Brep {
    let doc = Document::default();
    let at = [[0.0, 0.0], [X - CUT, 0.0], [X, CUT], [X, Y], [0.0, Y]];
    let p = |i: usize| Point2::new(at[i % 5][0], at[i % 5][1]);
    let outline = (0..5).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(Z));
    let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let upright = [Point3::new(X - CUT, 0.0, Z / 2.0)];
    let body = blended(&body, &upright, Size::Radius(mm(corner)), Proofs::Prove).unwrap();
    if low { cut_below(&body) } else { body }
}

fn cut_below(body: &Brep) -> Brep {
    let foot = [Point3::new(X, f64::midpoint(CUT, Y), 0.0)];
    let size = Size::Chamfer(Chamfer::Equal(mm(LOW)));
    blended(body, &foot, size, Proofs::Prove).unwrap()
}

/// The top's front edge, the rounded corner and the cut.
fn chain(corner: f64) -> [Point3; 3] {
    let back = corner * fmath::tan(FRAC_PI_8);
    let start = X - CUT - back;
    let half = (CUT - back * fmath::cos(FRAC_PI_4)) / 2.0;
    [
        Point3::new(start / 2.0, 0.0, Z),
        Point3::new(
            start + corner * fmath::sin(FRAC_PI_8),
            corner - corner * fmath::cos(FRAC_PI_8),
            Z,
        ),
        Point3::new(X - half, CUT - half, Z),
    ]
}

/// What a round of radius `r`, no larger than the corner's, takes along the chain. At the depth `w` it is
/// `wide(w)` across. It runs `X - CUT - corner tan(pi/8)` along the front, turns by 45 degrees about the
/// corner's axis, and along the cut to the side, at `X`, or to the slant where `w` is deeper than the strip:
/// there a point `s` in from the cut starts `s / sqrt 2` nearer the front.
fn plate_volume(corner: f64, r: f64) -> f64 {
    let wide = |w: f64| r - (r * r - (r - w) * (r - w)).max(0.0).sqrt();
    let back = corner * fmath::tan(FRAC_PI_8);
    let from = X - CUT + back * fmath::cos(FRAC_PI_4);
    let taken = |w: f64| {
        let s = wide(w);
        let end = X - (w - (Z - LOW)).max(0.0);
        let turned = FRAC_PI_4 * (corner * s - s * s / 2.0);
        s * (X - CUT - back) + turned + (end - from) * s * 2.0_f64.sqrt() + s * s / 2.0
    };
    vol(&plate(corner, true)) - over_depth(taken, r, r, Z - LOW)
}

/// Up to the corner's own radius, where the round's face there shrinks to a point.
#[test]
fn a_chain_is_rounded_onto_a_low_end_up_to_the_corners_radius() {
    for (corner, sizes) in [
        (8.0, [3.0, 4.0, 5.0, 8.0]),
        (5.0, [2.0, 3.9, 4.1, 5.0]),
        (4.0, [2.0, 3.0, 3.9, 4.0]),
    ] {
        let body = plate(corner, true);
        for r in sizes {
            let want = plate_volume(corner, r);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                rounds(&body, &chain(corner), r, want, 1e-6, proofs);
            }
        }
    }
}

/// The same far out, and turned there (PF12295): the front's round and the corner's wall
/// touch at one place, off which the stored numbers stand by a rounding, and the trim's cut was refused there.
#[test]
fn a_chain_is_rounded_onto_a_low_end_far_out() {
    let body = plate(8.0, true);
    let upright = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let turned = [
        Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0),
        Vec3::new(-0.6, 0.8 * 12.0 / 13.0, 0.8 * 5.0 / 13.0),
        Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0),
    ];
    let far = Point3::new(1e5, -7e4, 3e4);
    for [x, y, z] in [upright, turned] {
        let to = Affine::from_axes(x, y, z, far);
        let doc = Document::default();
        let mut e = body.edit();
        e.transform(&to, &doc).unwrap();
        let (moved, _) = e.finish(&doc).unwrap();
        let picks = chain(8.0).map(|p| far + x * p.x + y * p.y + z * p.z);
        for r in [4.0, 5.0, 7.0] {
            let want = plate_volume(8.0, r);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                rounds(&moved, &picks, r, want, 1e-5, proofs);
            }
        }
    }
}

/// Past the corner's radius the plate rounded first and cut from below afterwards is the same body.
#[test]
fn a_chain_is_rounded_onto_a_low_end_past_the_corners_radius() {
    for (corner, r) in [(4.0, 4.5), (4.0, 6.0), (8.0, 9.5)] {
        let mut picks = chain(corner);
        let size = Size::Radius(mm(r));
        let whole = blended(&plate(corner, false), &picks, size, Proofs::Sample).unwrap();
        let want = vol(&cut_below(&whole));
        let body = plate(corner, true);
        rounds(&body, &picks, r, want, 1e-4, Proofs::Sample);
        picks.reverse();
        rounds(&body, &picks, r, want, 1e-4, Proofs::Sample);
    }
}

/// `body` with its one face that holds `on` split by the plane through `at` square to `n`; the face's two
/// parts.
fn divided(body: &Brep, on: impl Fn(Point3) -> bool, at: Point3, n: Vec3) -> (Brep, [FaceId; 2]) {
    let held = |b: &Brep| -> Vec<FaceId> {
        b.faces()
            .filter(|f| f.uses().all(|u| on(u.start().point())))
            .map(scx_brep::Face::id)
            .collect()
    };
    let [face] = held(body)[..] else {
        panic!("one face")
    };
    let side = if n.x.abs() < 0.5 * n.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    let by = Surface::Plane(Plane::new(Frame::new(at, n, side).unwrap()));
    let out = within(Proofs::Prove, |cx| {
        split_faces(body, &[face], &[Tool::Surface(&by)], cx)
    })
    .unwrap()
    .body;
    let [a, b] = held(&out)[..] else {
        panic!("two parts")
    };
    (out, [a, b])
}

/// The chain of a plate with a corner of 4 rounded at 6.
fn over(body: &Brep) -> Result<Blended, InsertError> {
    let ask = asked(body, &chain(4.0), Size::Radius(mm(6.0)));
    within(Proofs::Sample, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
}

/// A line drawn across a face the round does not reach stays, at whatever height: level with the foot of
/// what is filled in under the low end, and beside it. So does one across the slant itself, clear of the
/// fill. Each part of the divided face is still itself.
#[test]
fn a_line_across_another_face_stays_where_it_is() {
    let body = plate(4.0, true);
    let whole = over(&body).unwrap().done.body;
    let (want, faces) = (vol(&whole), whole.faces().count());
    let back = |p: Point3| (p.y - Y).abs() < 1e-9;
    let slant = |p: Point3| (p.x - p.z - X + LOW).abs() < 1e-9;
    let mut cases: Vec<(Brep, [FaceId; 2])> = [5.9, 6.0, 6.1, 7.0]
        .map(|z| divided(&body, back, Point3::new(0.0, Y, z), Vec3::Z))
        .into();
    cases.push(divided(&body, slant, Point3::new(X, 40.0, 0.0), Vec3::Y));
    for (k, (body, parts)) in cases.into_iter().enumerate() {
        let made = over(&body).unwrap_or_else(|e| panic!("{k}: {e}")).done;
        assert_eq!(made.body.faces().count(), faces + 1, "{k}");
        assert!((vol(&made.body) - want).abs() < 1e-6, "{k}");
        let went = parts.map(|f| made.changes.faces.kept(f));
        assert!(went.iter().all(|to| to.len() == 1), "{k}: {went:?}");
        assert_ne!(went[0], went[1], "{k}");
        if k < 4 {
            assert_eq!(went, parts.map(|f| vec![f]), "{k}");
        }
        let full = within(Proofs::Sample, |cx| {
            scx_check::check(&made.body, cx, Scope::Full)
        });
        assert!(full.unwrap().list.is_empty(), "{k}");
    }
}

/// A line across the slant that the fill would cover in part would not come back whole: refused.
#[test]
fn a_line_under_the_fill_is_refused() {
    let slant = |p: Point3| (p.x - p.z - X + LOW).abs() < 1e-9;
    // from the far end of the strip's foot to the foot of the slant's edge on the cut
    let (from, to) = (Point3::new(X, Y, LOW), Point3::new(X - LOW, CUT - LOW, 0.0));
    let across = (to - from).cross(Vec3::new(1.0, 0.0, -1.0));
    let (body, _) = divided(&plate(4.0, true), slant, from, across);
    let e = over(&body).map(|m| vol(&m.done.body)).unwrap_err();
    assert!(matches!(e, InsertError::Unrolled { .. }), "{e:?}");
}

/// Every part of the way is on the caller's balance, the last included. The operation is asked as a step:
/// what `blend_with` reads after it only adds a notice, and is left out where the balance ends there.
#[test]
fn a_short_balance_ends_a_chain_onto_a_low_end() {
    let body = plate(4.0, true);
    let doc = Document::default();
    let ask = [asked(&body, &chain(4.0), Size::Radius(mm(6.0)))];
    let on = |grant: u64| {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_step(&body, &ask, &BlendOptions::default(), cx).map(|m| m.done.report.work)
    };
    let work = on(u64::MAX).unwrap();
    assert_eq!(on(work).unwrap(), work);
    for grant in [work / 4, work / 2, work - 1] {
        let e = on(grant).unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{grant} of {work}: {e:?}"
        );
    }
}
