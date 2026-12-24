// Written for solidcorex. Apache-2.0.
//! Row `PF3003`: a planar NURBS face that folds over itself is found by the full check
//! (`scx_check::Finding::FaceFolds`), and a face that does not fold is not (row `PF6936`: a fold
//! away from the corners, trims, and folds shallower than the zone).
//!
//! The dart is the quadrilateral `(0,0), (4,0), (t,t), (0,4)`, reflex at `(t,t)` for `t < 2`.
//! Its bilinear patch over the unit square has the Jacobian `16 - 4(4 - t)(u + v) + ...`,
//! `8 t - 16 < 0` at the reflex corner and `16 > 0` at the origin: it folds near `(1,1)`.
//! For `t` in `(1.6, 2)` the pin's 5 by 5 grid inside the box misses it (row `PF2987`'s
//! review, F3): at `t = 1.8` the face's normal at uv `(0.99, 0.99)` points down.
//! Row `PF7027`: so is a curved face whose two sheets lie within the zone of each other.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, Undecided};
use scx_make::{Bound, EditableError, EditableUnsupported, editable_sheet, nurbs_sheet, sheet};
use scx_num::budget::Stop;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::powi;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

/// The bilinear patch over the unit square through the four corners, rows by u: `p00`,
/// `p10` (u = 1), `p01` (v = 1), `p11`.
fn bilinear(p00: [f64; 3], p10: [f64; 3], p01: [f64; 3], p11: [f64; 3]) -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        k(),
        k(),
        Net::new(2, 2, vec![p00, p01, p10, p11]).unwrap(),
        None,
    )
    .unwrap()
}

/// The dart's patch at height 1, mapped by `place`.
fn dart(t: f64, place: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
    bilinear(
        place([0.0, 0.0, 1.0]),
        place([4.0, 0.0, 1.0]),
        place([0.0, 4.0, 1.0]),
        place([t, t, 1.0]),
    )
}

/// A turn about a skew axis and a shift: the net's points no longer lie on a plane exactly.
fn tilted(p: [f64; 3]) -> [f64; 3] {
    let (c, s) = (0.6_f64, 0.8_f64);
    let (c2, s2) = (0.28_f64, 0.96_f64);
    // about x by (c, s), then about z by (c2, s2)
    let (x, y, z) = (p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]);
    [c2 * x - s2 * y + 10.1, s2 * x + c2 * y - 3.7, z + 0.3]
}

fn sheet_of(s: NurbsSurface<3>, trim: Option<&Bound>) -> Brep {
    nurbs_sheet(s, trim, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn folds(b: &Brep, scope: Scope) -> Vec<[Point2; 2]> {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), scope).unwrap();
    found
        .list
        .iter()
        .filter_map(|f| match f {
            Finding::FaceFolds { at, .. } => Some(*at),
            _ => None,
        })
        .collect()
}

/// The dart's Jacobian `4 (4 - (4 - t)(u + v))` at `at[0]` and `at[1]` has opposite signs.
/// (`S = 4u + (t - 4) u v, 4v + (t - 4) u v`, so `J = 16 + 4 (t - 4)(u + v)`.)
fn at_the_dart(t: f64, at: [Point2; 2]) {
    let [a, b] = at.map(|p| 16.0 + 4.0 * (t - 4.0) * (p.x + p.y));
    assert!(a * b < 0.0, "{at:?}: {a} {b}");
}

#[test]
fn a_dart_sheet_that_folds_is_found_at_its_reflex_corner() {
    for t in [1.0, 1.7, 1.8, 1.95] {
        let b = sheet_of(dart(t, |p| p), None);
        // the fold the grid misses: the normal turns over near the reflex corner
        if let scx_surface::Surface::Nurbs(n) = b.faces().next().unwrap().surface() {
            let at = |u, v| {
                scx_surface::Surface::Nurbs(n.clone())
                    .normal(Point2::new(u, v), [Approach::Below; 2])
                    .unwrap()
                    .z
            };
            assert!(at(0.01, 0.01) * at(0.99, 0.99) < 0.0, "t {t}");
        }
        let full = folds(&b, Scope::Full);
        assert_eq!(full.len(), 1, "t {t}: {full:?}");
        at_the_dart(t, full[0]);
        // the feature scope asks it too; the import scope does not
        assert_eq!(folds(&b, Scope::Feature), full);
        assert!(folds(&b, Scope::Import).is_empty());
    }
}

#[test]
fn a_tilted_dart_is_found_through_its_rounding() {
    let b = sheet_of(dart(1.8, tilted), None);
    let full = folds(&b, Scope::Full);
    assert_eq!(full.len(), 1, "{full:?}");
    at_the_dart(1.8, full[0]);
}

#[test]
fn a_convex_quadrilateral_does_not_fold() {
    for t in [2.0, 2.2, 3.0] {
        assert!(
            folds(&sheet_of(dart(t, |p| p), None), Scope::Full).is_empty(),
            "t {t}"
        );
        assert!(
            folds(&sheet_of(dart(t, tilted), None), Scope::Full).is_empty(),
            "t {t}"
        );
    }
    // a square, and a triangle with a pole at a corner (that corner is not signed)
    let sq = bilinear([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]);
    assert!(folds(&sheet_of(sq, None), Scope::Full).is_empty());
}

/// A net that folds outside its face is not asked: the face is its trim, the region away
/// from the reflex corner, where the patch turns one way only (`PF2850`'s net folds past its
/// trim too).
#[test]
fn a_fold_past_the_trim_is_not_listed() {
    let bx = Bound::Box(Extent2d::from_bounds(0.0, 0.0, 0.4, 0.4).unwrap());
    let b = sheet_of(dart(1.8, |p| p), Some(&bx));
    assert!(folds(&b, Scope::Full).is_empty());
}

/// The top of a box 2 by 3 as a bicubic of one span, at height 1, its inner control point
/// `(2/3, 1)` moved by `-s` along x: `x = 2u - s B1(u) B1(v)`, `y = 3v` (`B1 = 3t(1-t)^2`).
/// The Jacobian `3 (2 - s B1'(u) B1(v))` is least on `u = 0` at `v = 1/3`: `3 (2 - 4s/3)`,
/// zero at `s = 1.5`, and 6 at every corner. Past 1.5 the top turns back over `x < 0` by
/// `-min x(u, 1/3)`: 8.95e-6 at 1.509, 1.10e-5 at 1.51, about `(s - 1.5)^2 / 9`.
fn pushed(s: f64, weights: bool, place: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..4)
        .flat_map(|i| (0..4).map(move |j| (i, j)))
        .map(|(i, j)| {
            let push = if (i, j) == (1, 1) { s } else { 0.0 };
            place([2.0 * f64::from(i) / 3.0 - push, f64::from(j), 1.0])
        })
        .collect();
    // weights a^i b^j are the same surface in other parameters
    let w = weights.then(|| {
        let w = (0..4).flat_map(|i| (0..4).map(move |j| powi(1.5, i) * powi(0.75, j)));
        Net::new(4, 4, w.collect()).unwrap()
    });
    NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), w).unwrap()
}

/// What the full check says of the sheet's fold: found, or (`false`) clean; never undecided.
fn found(b: &Brep) -> bool {
    let f = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    let open = |u: &Undecided| matches!(u, Undecided::FaceFolds { .. });
    assert!(!f.undecided.iter().any(open), "{:?}", f.undecided);
    !folds(b, Scope::Full).is_empty()
}

/// A turn, then a shift far along x.
fn far(p: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = tilted(p);
    [x + 2000.0, y, z]
}

/// The row's case: the fold lies on one side of the box, away from the corners, and is
/// reported once it turns back by more than the zone, 1e-5: at 1.51, not at 1.509 (within a
/// few hundredths of the zone the search may leave it undecided). At 1.5 the Jacobian touches
/// zero at a point, no fold; at 1.501 the top turns back by 1.1e-7, one place.
#[test]
fn a_fold_away_from_the_corners_is_found_past_the_zone() {
    for (s, folded) in [
        (0.0, false),
        (1.0, false),
        (1.4, false),
        (1.49, false),
        (1.5, false),
        (1.501, false),
        (1.509, false),
        (1.51, true),
        (1.52, true),
        (1.6, true),
        (2.0, true),
        (4.67, true),
    ] {
        for weights in [false, true] {
            let name = format!("s {s}, weights {weights}");
            assert_eq!(
                found(&sheet_of(pushed(s, weights, |p| p), None)),
                folded,
                "{name}"
            );
            assert_eq!(
                found(&sheet_of(pushed(s, weights, tilted), None)),
                folded,
                "{name}, turned"
            );
            assert_eq!(
                found(&sheet_of(pushed(s, weights, far), None)),
                folded,
                "{name}, turned at x 2000"
            );
        }
    }
}

/// The places it names turn opposite ways, by the closed form of the Jacobian.
#[test]
fn the_fold_s_two_places_turn_opposite_ways() {
    for s in [1.51, 1.6, 2.0, 4.67] {
        let at = folds(&sheet_of(pushed(s, false, |p| p), None), Scope::Full);
        let [a, b] = at[0].map(|p| {
            let (u, v) = (p.x, p.y);
            2.0 - s * 3.0 * (1.0 - u) * (1.0 - 3.0 * u) * 3.0 * v * (1.0 - v) * (1.0 - v)
        });
        assert!(a * b < 0.0, "s {s}: {at:?}");
    }
}

/// Cut from the same net, a face that leaves the folded part out does not fold, and one that
/// keeps some of it does. At `s = 2` the Jacobian is `6 - 18 (1-u)(1-3u) B1(v)`, positive
/// for `u > 0.1` (`18 . 0.9 . 0.7 . 4/9 = 5.04`) and zero at `u = 0.0657` on `v = 1/3`.
#[test]
fn a_trim_that_leaves_the_fold_out_does_not_fold() {
    for (u0, folded) in [(0.1, false), (0.07, false), (0.03, true)] {
        let bx = Bound::Box(Extent2d::from_bounds(u0, 0.0, 1.0, 1.0).unwrap());
        for place in [(|p| p) as fn([f64; 3]) -> [f64; 3], tilted] {
            let b = sheet_of(pushed(2.0, false, place), Some(&bx));
            assert_eq!(found(&b), folded, "from u {u0}");
        }
    }
    // a face wholly on the folded part is one sheet, turned over
    let bx = Bound::Box(Extent2d::from_bounds(0.0, 0.3, 0.03, 0.36).unwrap());
    assert!(!found(&sheet_of(pushed(2.0, false, |p| p), Some(&bx))));
}

/// The dart with its reflex corner raised by a half leaves its plane by far more than the zone
/// where it turns: no part of it lies over another.
#[test]
fn a_dart_raised_at_its_reflex_corner_does_not_fold() {
    let s = bilinear(
        [0.0, 0.0, 1.0],
        [4.0, 0.0, 1.0],
        [0.0, 4.0, 1.0],
        [1.8, 1.8, 1.5],
    );
    assert!(!found(&sheet_of(s, None)));
}

/// [`pushed`] with the same point raised by `h` too (row `PF7027`).
fn raised(s: f64, h: f64) -> NurbsSurface<3> {
    let raise = |p: [f64; 3]| {
        let [x, y, z] = p;
        // the pushed point alone is off the grid of thirds
        let on = y == 1.0 && x == 2.0 / 3.0 - s;
        [x, y, if on { z + h } else { z }]
    };
    pushed(s, false, raise)
}

/// A curved top that turns back over itself folds where the two sheets lie within the zone of each
/// other: raised by 1e-4, the turned part lies 1e-5 or less over the rest beside its turn. Raised by
/// 1.1 it bends round with room to spare, and at `s = 1.4` nothing turns back. Cut to `u > 0.4`,
/// past the turn, the first is clean.
#[test]
fn a_curved_top_folds_where_it_lies_over_itself() {
    for s in [1.6, 2.0, 3.0] {
        assert!(found(&sheet_of(raised(s, 1e-4), None)), "s {s}");
        assert!(!found(&sheet_of(raised(s, 1.1), None)), "s {s}, room");
    }
    assert!(!found(&sheet_of(raised(1.4, 1e-4), None)));
    let kept = Bound::Box(Extent2d::from_bounds(0.4, 0.1, 0.9, 0.9).unwrap());
    assert!(!found(&sheet_of(raised(1.6, 1e-4), Some(&kept))));
}

/// A bicubic net of one span on the unit square, from its control points: `at(i, j, b)`, `b` one at
/// the inner point `(1, 1)` and zero at the others.
fn bicubic(at: impl Fn(f64, f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..4)
        .flat_map(|i| (0..4).map(move |j| (i, j)))
        .map(|(i, j)| {
            at(
                f64::from(i),
                f64::from(j),
                if (i, j) == (1, 1) { 1.0 } else { 0.0 },
            )
        })
        .collect();
    NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

/// `(2u - s B, 3v + B/2, 1 + h B)`, `B = B1(u) B1(v)`: past `s = 1.5` it turns back over itself, the
/// turned part `h` times as far over the rest as `B` says.
fn leaning(s: f64, h: f64) -> NurbsSurface<3> {
    bicubic(|i, j, b| [2.0 * i / 3.0 - s * b, j + 0.5 * b, 1.0 + h * b])
}

/// A fold the check proves is a finding; a sound face it cannot settle is an undecided one and no
/// finding, in both scopes that ask and in both modes. The two are the same top but for how far the
/// turned part stands over the rest.
///
/// The height tells `B`, and with it `v` and then `u`: neither passes through itself. What counts is
/// how far beside the turn the two parts stay within the zone, 1e-5. At `v = 1/3`, `s = 2` the turn is
/// at `u = 0.0657`, with `x'' = 9.6` and `B' = 1` there. Over a step `d` of `u` across the turn the parts
/// lie `h d` apart at most `x'' (d / 2)^2 / 2` beside it: at `h = 0.02`, `d = 5e-4`, 3e-7, a
/// thirtieth of the zone, so no disc as wide as the zone is covered twice. At `h = 1e-4`, `d = 0.1`
/// and that is 0.01, a thousand zones.
///
/// A search that settles the sound one is to move it to the clean cases, and another in its place.
#[test]
fn a_sound_face_left_undecided_is_told_from_a_fold() {
    use scx_num::cert::Proofs;
    let (fold, sound) = (
        sheet_of(leaning(2.0, 1e-4), None),
        sheet_of(leaning(2.0, 0.02), None),
    );
    let clear = sheet_of(leaning(1.6, 0.02), None);
    let d = doc();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for scope in [Scope::Full, Scope::Feature] {
            let asked = |b: &Brep| {
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                scx_check::check(b, &mut cx, scope).unwrap()
            };
            let name = format!("{proofs:?} {scope:?}");
            let got = asked(&fold);
            let on = fold.faces().next().unwrap().id();
            assert!(
                matches!(got.list[..], [Finding::FaceFolds { face, .. }] if face == on),
                "{name}: {:?}",
                got.list
            );
            assert!(got.undecided.is_empty(), "{name}: {:?}", got.undecided);
            let got = asked(&sound);
            let on = sound.faces().next().unwrap().id();
            assert!(got.list.is_empty(), "{name}: {:?}", got.list);
            assert_eq!(got.undecided, [Undecided::FaceFolds { face: on }], "{name}");
            assert!(!got.is_clean() && !got.ran_short(), "{name}");
            assert!(asked(&clear).is_clean(), "{name}");
        }
    }
}

/// The review's repro: the dart's plane face made editable, its Coons patch the bilinear
/// dart. Built (owed `CoonsFold`, the grid misses it), the full check finds the fold;
/// refused, it is refused as folding.
#[test]
fn the_plane_edit_repro_never_passes_folded() {
    let t = 1.8;
    let pts = [(0.0, 0.0), (4.0, 0.0), (t, t), (0.0, 4.0)];
    let segs: Vec<Segment> = (0..4)
        .map(|k| {
            let (a, b) = (pts[k], pts[(k + 1) % 4]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plane = sheet(&[region], &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    let got = editable_sheet(
        &plane.body,
        plane.faces.faces[0],
        &mut PlainCx::new().cx(&doc()),
    );
    match got {
        Ok(Some(m)) => {
            let full = folds(&m.body, Scope::Full);
            assert_eq!(full.len(), 1, "{full:?}");
        }
        Err(EditableError::Unsupported(EditableUnsupported::Folds)) => {}
        other => panic!("{other:?}"),
    }
}
