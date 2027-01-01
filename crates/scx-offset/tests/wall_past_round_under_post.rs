// Written for solidcorex. Apache-2.0.
//! A shell whose wall is as thick as the round under an overhang, or thicker (row PF13425, #4148).
//!
//! A cylinder or cone stands on a box and hangs over its front; the hollow edge between the front and the
//! overhang's flat underside is rounded or chamfered. The upright edge between the front and the post's side runs from the
//! box's top down to the round's lower line. The wall lowers the top and not the line, so moved in the edge is
//! the round less the wall long: gone where they are equal, and the other way round past that.
//!
//! **Volumes.** By hand, level by level: at each height the part is the box's outline, a disc, or the piece of
//! a disc in front of a line, each in closed form, summed over the height on no code of the kernel.
#![allow(clippy::indexing_slicing, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

use crate::past_an_end::{block, mm, with};

/// The box's size, the post's axis, its radius at the foot, its height, how much its radius grows per height, and
/// where its seam is, in radians from +X; whether the edge is chamfered, not rounded.
#[derive(Clone, Copy, Debug)]
struct Part {
    size: [f64; 3],
    at: [f64; 2],
    r: f64,
    high: f64,
    slope: f64,
    seam: f64,
    bevel: bool,
}

/// The post hangs 5.4 over the front.
const PART: Part = Part {
    size: [46., 31., 11.],
    at: [23., 11.],
    r: 16.4,
    high: 20.,
    slope: 0.,
    seam: 0.,
    bevel: false,
};

/// The rounds and walls: thinner, equal and thicker.
const SIZES: [[f64; 2]; 7] = [
    [1., 0.6],
    [1., 1.],
    [1., 2.],
    [1.5, 2.5],
    [2., 1.4],
    [2., 2.],
    [2., 3.],
];

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn under<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// The part, the edge under the overhang rounded by `round`.
fn part(p: Part, round: f64) -> Brep {
    let x = Vec3::new(cos(p.seam), sin(p.seam), 0.);
    let on = Frame::new(Point3::new(p.at[0], p.at[1], p.size[2]), Vec3::Z, x).unwrap();
    let post = under(&Settings::new(), |cx| {
        if p.slope == 0. {
            scx_make::cylinder(&on, mm(p.r), mm(p.high), cx)
                .unwrap()
                .body
        } else {
            let ends = [mm(p.r), mm(p.r + p.slope * p.high)];
            scx_make::cone(&on, ends, mm(p.high), cx).unwrap().body
        }
    });
    let b = with(&block([0.; 3], p.size), &[post]);
    // the edge along the front with the overhang over it
    let half = (p.r * p.r - p.at[1] * p.at[1]).sqrt();
    let hollow = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        [interval.min(), interval.mid(), interval.max()]
            .iter()
            .all(|&t| {
                let q = curve.point(t);
                let off = (q.x - p.at[0]).abs();
                q.y.abs() < 1e-9 && (q.z - p.size[2]).abs() < 1e-9 && off < half + 1e-9
            })
    };
    let edges: Vec<_> = b.edges().filter(hollow).map(scx_brep::Edge::id).collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: if p.bevel {
            Size::Chamfer(Chamfer::Equal(mm(round)))
        } else {
            Size::Radius(mm(round))
        },
        section: if p.bevel {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    under(&Settings::new(), |cx| blend(&b, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// The faces with every corner at the height `z`.
fn level(b: &Brep, z: f64) -> Vec<FaceId> {
    let flat = |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().z - z).abs() < 1e-9);
    b.faces().filter(flat).map(scx_brep::Face::id).collect()
}

/// The area of the disc of radius `r` about `c` between the lines at `lo` and `hi`.
fn between(r: f64, c: f64, lo: f64, hi: f64) -> f64 {
    let to = |y: f64| {
        let v = (y - c).clamp(-r, r);
        let half = (r * r - v * v).max(0.).sqrt();
        v * half + r * r * atan2(v, half)
    };
    (to(hi) - to(lo)).max(0.)
}

/// The volume of the part with every face moved out by `m`, between the heights `from` and `to`.
fn volume(p: Part, round: f64, m: f64, [from, to]: [f64; 2]) -> f64 {
    let (top, q) = (p.size[2], round - m);
    let lean = (1. + p.slope * p.slope).sqrt();
    let radius = |z: f64| p.r + p.slope * (z - top) + m * lean;
    let root = 2f64.sqrt();
    // the blend stands on the front's plane below its lower line, and comes forward above it
    let front = |z: f64| {
        if p.bevel {
            return (top - round - z - m * root).min(-m);
        }
        let up = (z - top + round).max(0.);
        -round + (q * q - up * up).max(0.).sqrt()
    };
    let area = |z: f64| {
        let (lo, hi) = (
            if z > top - m { -1e3 } else { front(z) },
            if z > top + m { 1e3 } else { -m },
        );
        between(radius(z), p.at[1], lo, hi)
    };
    let line = if p.bevel {
        top - round - m * (root - 1.)
    } else {
        top - round
    };
    let mut cuts = [line, top - m, top + m, to];
    cuts.sort_by(f64::total_cmp);
    let least = line.min(top + m);
    let mut sum = (p.size[0] + 2. * m) * (p.size[1] + 2. * m) * (top + m - from);
    for w in cuts.windows(2).filter(|w| w[0] >= least && w[1] > w[0]) {
        let n = 20_000_u32;
        for i in 0..n {
            // even in the angle, for the roots at the pieces' ends
            let a = PI * (f64::from(i) + 0.5) / f64::from(n);
            let z = w[0] + (w[1] - w[0]) * 0.5 * (1. - cos(a));
            sum += area(z) * sin(a) * 0.5 * PI / f64::from(n) * (w[1] - w[0]);
        }
    }
    sum
}

/// Which ends are open: the box's bottom, the post's top.
type Open = [bool; 2];

const TOP: Open = [false, true];

/// The volume of the shell by the wall `t`, inward.
fn by_hand(p: Part, round: f64, t: f64, [bottom, top]: Open) -> f64 {
    let high = p.size[2] + p.high;
    let from = if bottom { 0. } else { t };
    let to = if top { high } else { high - t };
    volume(p, round, 0., [0., high]) - volume(p, round, -t, [from, to])
}

fn opened(b: &Brep, p: Part, [bottom, top]: Open) -> Vec<FaceId> {
    let bottom = bottom.then(|| level(b, 0.));
    let top = top.then(|| level(b, p.size[2] + p.high));
    [bottom, top].into_iter().flatten().flatten().collect()
}

/// `b` shelled by `t` inward under `settings` is sound and has the volume `want`.
fn builds(b: &Brep, faces: &[FaceId], t: f64, want: f64, settings: &Settings, what: &str) {
    under(settings, |cx| {
        let made = shell(b, faces, mm(-t), Join::Extend, cx);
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

#[test]
fn a_wall_as_thick_or_thicker_is_shelled_past_the_round() {
    for [round, t] in SIZES {
        let (b, want) = (part(PART, round), by_hand(PART, round, t, TOP));
        for proofs in BOTH {
            let settings = Settings::new().with_proofs(proofs);
            let what = format!("{round} {t} {proofs:?}");
            builds(&b, &opened(&b, PART, TOP), t, want, &settings, &what);
        }
    }
}

/// Every face an exact spline and none read back as what it was written from: the same bodies.
#[test]
fn a_part_all_of_splines_is_shelled_alike_past_the_round() {
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    for [round, t] in [[1., 1.], [1., 2.], [2., 3.]] {
        let b = scx_bodyq::nurbs_twin(&part(PART, round), &[]).unwrap().body;
        let want = by_hand(PART, round, t, TOP);
        let what = format!("{round} {t}");
        builds(&b, &opened(&b, PART, TOP), t, want, &settings, &what);
    }
}

/// A chamfer's lower line moves too, by less than the wall. Past its end the shell came out with a wrong
/// volume and no finding, from a wall of 0.71 chamfers up.
#[test]
fn a_chamfered_overhang_is_shelled_past_the_round() {
    let p = Part {
        bevel: true,
        ..PART
    };
    for [size, t] in SIZES {
        let (b, want) = (part(p, size), by_hand(p, size, t, TOP));
        for proofs in BOTH {
            let settings = Settings::new().with_proofs(proofs);
            let what = format!("{size} {t} {proofs:?}");
            builds(&b, &opened(&b, p, TOP), t, want, &settings, &what);
        }
    }
}

/// To either side of equal the edge is a hair long, or closes where its ends are one place.
#[test]
fn a_wall_a_hair_off_is_shelled_past_the_round() {
    let b = part(PART, 1.);
    for off in [1e-7, 1e-6, 5e-6, 1e-5, 1.1e-5, 2e-5, 1e-4] {
        for t in [1. - off, 1. + off] {
            let want = by_hand(PART, 1., t, TOP);
            let faces = opened(&b, PART, TOP);
            builds(&b, &faces, t, want, &Settings::new(), &format!("{t}"));
        }
    }
}

#[test]
fn any_ends_may_be_open_past_the_round() {
    for [round, t] in [[1., 1.], [1., 2.]] {
        let b = part(PART, round);
        for open in [[true, false], TOP, [true, true], [false, false]] {
            let want = by_hand(PART, round, t, open);
            let what = format!("{round} {t} {open:?}");
            let faces = opened(&b, PART, open);
            builds(&b, &faces, t, want, &Settings::new(), &what);
        }
    }
}

/// The post's side leans either way.
#[test]
fn a_cone_that_hangs_over_is_shelled_past_the_round() {
    for slope in [-0.1, 0.1, 0.3] {
        let p = Part { slope, ..PART };
        for [round, t] in [[1., 1.], [1., 2.]] {
            let (b, want) = (part(p, round), by_hand(p, round, t, TOP));
            let what = format!("{slope} {round} {t}");
            builds(&b, &opened(&b, p, TOP), t, want, &Settings::new(), &what);
        }
    }
}

/// The post's seam over the box, in the overhang, and on the upright edge itself.
#[test]
fn the_posts_seam_may_be_anywhere_past_the_round() {
    let half = (PART.r * PART.r - PART.at[1] * PART.at[1]).sqrt();
    let corner = -atan2(PART.at[1], half);
    for seam in [0.6131, 1.226, 1.9, PI / 2., PI, 1.5 * PI, corner] {
        let p = Part { seam, ..PART };
        for [round, t] in [[1., 1.], [1., 2.]] {
            let (b, want) = (part(p, round), by_hand(p, round, t, TOP));
            let what = format!("{seam} {round} {t}");
            builds(&b, &opened(&b, p, TOP), t, want, &Settings::new(), &what);
        }
    }
}

/// The part turned in space and far from the origin.
#[test]
fn a_part_turned_in_space_is_shelled_alike_past_the_round() {
    let axis = Vec3::new(0.36, 0.48, 0.8);
    let map = Affine::rotation(Point3::new(700., -300., 90.), axis, 0.83).unwrap();
    for [round, t] in [[1., 1.], [1., 2.]] {
        let b = part(PART, round);
        let faces = opened(&b, PART, TOP);
        let (mut draft, doc) = (b.into_draft(), Document::default());
        draft.transform(&map, &doc).unwrap();
        let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let want = by_hand(PART, round, t, TOP);
        let what = format!("{round} {t}");
        builds(&b, &faces, t, want, &Settings::new(), &what);
    }
}
