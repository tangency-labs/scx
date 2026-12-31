// Written for solidcorex. Apache-2.0.
//! A shell of a box with a rounded upright edge under a cylinder that hangs over its side (row PF12993).
//!
//! The box's top and the cylinder's underside lie in one plane and look opposite ways. They meet in a corner
//! where the box's side and the cylinder pass it, and each moves off the other by the wall: the corner
//! becomes an upright edge of the side and the cylinder, two walls long.
//!
//! **Volumes.** By hand from the sections at each height, which are the box's outline, the cylinder's, or
//! both together, each moved by the wall; an area is summed over strips in y, on no code of the kernel.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

use crate::past_an_end::{block, mm, with};

/// The box, 40 x 30 x 15, and how high the cylinder on it is.
const BOX: [f64; 3] = [40., 30., 15.];
const HIGH: f64 = 12.;

/// The cylinder: its axis, its radius and where its seam is, in radians from +X.
#[derive(Clone, Copy, Debug)]
struct Post {
    at: [f64; 2],
    r: f64,
    seam: f64,
}

const fn post(at: [f64; 2], r: f64) -> Post {
    Post { at, r, seam: 0. }
}

/// Which ends are open.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Open {
    Bottom,
    Top,
    Both,
    None,
}

fn under<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// The part: the upright edge at the origin rounded by `round`.
fn part(round: f64, p: Post) -> Brep {
    let b = block([0.; 3], BOX);
    let upright = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()].iter().all(|&t| {
            let q = curve.point(t);
            q.x.abs() < 1e-9 && q.y.abs() < 1e-9
        }),
        EdgeShape::Collapsed => false,
    };
    let ask = BlendAsk {
        edges: (b.edges().filter(upright))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(round)),
        section: Section::Circle,
    };
    let b = under(&Settings::new(), |cx| blend(&b, &[ask], cx))
        .unwrap()
        .done
        .body;
    let x = Vec3::new(cos(p.seam), sin(p.seam), 0.);
    let on = Frame::new(Point3::new(p.at[0], p.at[1], BOX[2]), Vec3::Z, x).unwrap();
    let rod = under(&Settings::new(), |cx| {
        scx_make::cylinder(&on, mm(p.r), mm(HIGH), cx)
    });
    with(&b, &[rod.unwrap().body])
}

/// The faces with every corner at the height `z`.
fn level(b: &Brep, z: f64) -> Vec<FaceId> {
    let flat = |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().z - z).abs() < 1e-9);
    b.faces().filter(flat).map(scx_brep::Face::id).collect()
}

/// The areas of the box's outline moved out by `d`, the cylinder's, and what they share.
fn areas(round: f64, p: Post, d: f64) -> [f64; 3] {
    let (r, n) = ((round + d).max(0.), 200_000_u32);
    let (lo, hi) = (-20., 60.);
    let step = (hi - lo) / f64::from(n);
    let mut sums = [0.; 3];
    for i in 0..n {
        let y = lo + step * (f64::from(i) + 0.5);
        let mut spans = [[0., 0.]; 2];
        if y > -d && y < BOX[1] + d {
            // into the rounded corner
            let into = (r - d - y).max(0.);
            spans[0] = [-d + r - (r * r - into * into).max(0.).sqrt(), BOX[0] + d];
        }
        let half = ((p.r + d) * (p.r + d) - (y - p.at[1]) * (y - p.at[1])).max(0.);
        spans[1] = [p.at[0] - half.sqrt(), p.at[0] + half.sqrt()];
        let [a, b] = spans;
        let both = (a[1].min(b[1]) - a[0].max(b[0])).max(0.);
        for (s, len) in sums.iter_mut().zip([a[1] - a[0], b[1] - b[0], both]) {
            *s += step * len;
        }
    }
    sums
}

/// The shell's volume, the wall moved out by `d` (in where negative).
fn by_hand(round: f64, p: Post, open: Open, d: f64) -> f64 {
    let [stock, ..] = areas(round, p, 0.);
    let solid = stock * BOX[2] + PI * p.r * p.r * HIGH;
    let [a, c, both] = areas(round, p, d);
    let from = if matches!(open, Open::Bottom | Open::Both) {
        0.
    } else {
        -d
    };
    let to = BOX[2]
        + HIGH
        + if matches!(open, Open::Top | Open::Both) {
            0.
        } else {
            d
        };
    // over the two walls about the cylinder's foot the outlines overlap, or the skin has either
    let foot = if d < 0. { both } else { a + c - both };
    let moved = a * (BOX[2] - d.abs() - from) + foot * 2. * d.abs() + c * (to - BOX[2] - d.abs());
    (moved - solid).abs()
}

/// The faces open.
fn opened(b: &Brep, open: Open) -> Vec<FaceId> {
    let bottom = matches!(open, Open::Bottom | Open::Both).then(|| level(b, 0.));
    let top = matches!(open, Open::Top | Open::Both).then(|| level(b, BOX[2] + HIGH));
    [bottom, top].into_iter().flatten().flatten().collect()
}

/// `b` shelled by `d` under `settings` is sound and has the volume `want`.
fn builds(b: &Brep, faces: &[FaceId], d: f64, want: f64, settings: &Settings, what: &str) {
    under(settings, |cx| {
        let made = shell(b, faces, mm(d), Join::Extend, cx);
        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
        let check = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{what}: {check:?}");
        let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
        let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
        let got = scx_mass::volume(&made, accuracy, scratch, budget, &Stop::new());
        let got = got.unwrap().value;
        assert!((got - want).abs() < 1e-3, "{what}: {got} for {want}");
    });
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// Over the front, near the rounded edge and clear of it, over two sides and over the rounded edge itself.
const PLACES: [Post; 4] = [
    post([20., 8.], 10.),
    post([12., 8.], 10.),
    post([12., 10.], 14.),
    post([4., 4.], 6.),
];

/// Walls thinner than the round, and one thicker, whose cavity has a sharp edge there; the small cylinder has
/// no room beside the box's cavity for that one.
#[test]
fn a_box_with_a_rounded_upright_edge_is_shelled_under_a_cylinder_that_hangs_over() {
    for p in PLACES {
        let b = part(5., p);
        for d in [-1., -2., -5.4] {
            if p.r + d < 1. {
                continue;
            }
            let want = by_hand(5., p, Open::Bottom, d);
            for proofs in BOTH {
                let what = format!("{p:?} {d} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                builds(&b, &opened(&b, Open::Bottom), d, want, &settings, &what);
            }
        }
    }
}

/// Every opening, inward and outward.
#[test]
fn the_shell_is_right_whichever_ends_are_open_and_to_either_side() {
    for p in [PLACES[0], PLACES[3]] {
        let b = part(5., p);
        for open in [Open::Bottom, Open::Top, Open::Both, Open::None] {
            for d in [-1., 1.] {
                let want = by_hand(5., p, open, d);
                let what = format!("{p:?} {open:?} {d}");
                builds(&b, &opened(&b, open), d, want, &Settings::new(), &what);
            }
        }
    }
}

/// Every face an exact spline and none read back as what it was written from: the same bodies.
#[test]
fn a_part_all_of_splines_is_shelled_alike() {
    for p in PLACES {
        let b = scx_bodyq::nurbs_twin(&part(5., p), &[]).unwrap().body;
        for proofs in BOTH {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let want = by_hand(5., p, Open::Bottom, -1.);
            let what = format!("{p:?} {proofs:?}");
            builds(&b, &opened(&b, Open::Bottom), -1., want, &settings, &what);
        }
    }
}

/// The cylinder's seam in the overhang, over the box and beside a corner.
#[test]
fn the_cylinders_seam_may_be_anywhere() {
    for seam in [0.6131, 1.226, 1.9, PI / 2., PI, 3. * PI / 2., 4.0689, 5.3] {
        let p = Post { seam, ..PLACES[0] };
        let want = by_hand(5., p, Open::Bottom, -1.);
        let what = format!("{p:?}");
        let b = part(5., p);
        builds(
            &b,
            &opened(&b, Open::Bottom),
            -1.,
            want,
            &Settings::new(),
            &what,
        );
    }
}

/// The part turned in space and far from the origin.
#[test]
fn a_part_turned_in_space_is_shelled_alike() {
    let axis = Vec3::new(0.36, 0.48, 0.8);
    let map = Affine::rotation(Point3::new(700., -300., 90.), axis, 0.83).unwrap();
    for p in PLACES {
        let b = part(5., p);
        let faces = opened(&b, Open::Bottom);
        let (mut draft, doc) = (b.into_draft(), Document::default());
        draft.transform(&map, &doc).unwrap();
        let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let want = by_hand(5., p, Open::Bottom, -1.);
        builds(&b, &faces, -1., want, &Settings::new(), &format!("{p:?}"));
    }
}
