// Written for solidcorex. Apache-2.0.
//! PF4990 (SolidCraft failing-964 [43]): a notch cut into a spline sheet after the sheet is
//! folded. The fold leaves the sheet's spline wall and the notch's piece of it as two fits
//! of one wall, about 1e-8 apart, whose normals part by more than the shared region's shape
//! test allows at the resolution (the pin's `check_shape_match`, its angle the tolerance over
//! the patches' diagonal: 5e-6 over a wall 400 long is 1.25e-8). The pieces were cut as two
//! places and the classifier, with no bound for a NURBS piece on a NURBS face, refused it as
//! a wall thinner than the resolution.
//!
//! The minimal case: a sheet 400 long whose top is one cubic arch, extruded 1 deep, and a
//! notch 0.5 wide and 0.5 deep under the arch near one end, over the top half of the depth,
//! whose top is the arch's own piece there (de Casteljau's subdivision) with its two inner
//! control heights moved `+1e-8` and `-1e-8`: within 1e-8 of the arch, its slope off by up
//! to `6e-8`.
//!
//! Truth in closed form: each arch's control points sit evenly in `x` (a subdivision keeps
//! that), so `x` is linear in its parameter and the area under it is its width times the mean
//! of its control heights; the moves cancel in that mean. The sheet's volume is
//! `400 mean(1, 2, 1.5, 1)` and the notch's `0.5 w (mean(Y) - (Y0 + Y3) / 2 + 0.5)`, `w` its
//! width. The cut is one of the two walls over the notch, which part by at most 1e-8 over its
//! 0.25 square: the bound 1e-7 holds that and the volume integral's rounding (1e-12 of 550).
//!
//! The negative control pulls the notch 1e-4 down, ten resolutions off the arch: its top is
//! no longer one place with the sheet's, and the cut must leave the skin between them (a
//! piece read on the arch would take it, 2.5e-5 of volume).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use scx_bodyq::{PointClass, classify_point};
use scx_brep::RegionId;

const HALF: f64 = 200.0;
/// The sheet's arch: control heights, evenly in `x` over `[-200, 200]`.
const ARCH: [f64; 4] = [1.0, 2.0, 1.5, 1.0];
/// The notch's width and where it starts in the arch's parameter (`x = 100`).
const WIDTH: f64 = 0.5;
const T0: f64 = 0.75;
/// The move of the notch arch's inner control heights.
const MOVE: f64 = 1e-8;

fn cubic(p: [Point2; 4]) -> Segment {
    Segment::cubic(p[0], p[1], p[2], p[3])
}

fn rev(p: [Point2; 4]) -> [Point2; 4] {
    [p[3], p[2], p[1], p[0]]
}

/// The blossom of the cubic with control heights `y` at `(a, b, c)` (de Casteljau with three
/// parameters): the control heights of its piece over `[s, t]` are those at
/// `(s, s, s), (s, s, t), (s, t, t), (t, t, t)`.
fn blossom(y: [f64; 4], [a, b, c]: [f64; 3]) -> f64 {
    let lerp = |p: f64, q: f64, t: f64| p + (q - p) * t;
    let one = [
        lerp(y[0], y[1], a),
        lerp(y[1], y[2], a),
        lerp(y[2], y[3], a),
    ];
    let two = [lerp(one[0], one[1], b), lerp(one[1], one[2], b)];
    lerp(two[0], two[1], c)
}

/// The notch arch's control heights, its inner two moved by `+move_` and `-move_`, all
/// lowered by `down`.
fn notch_heights_of(width: f64, move_: f64, down: f64) -> [f64; 4] {
    let (s, t) = (T0, T0 + width / (2.0 * HALF));
    let mut y = [[s, s, s], [s, s, t], [s, t, t], [t, t, t]].map(|abc| blossom(ARCH, abc));
    y[1] += move_;
    y[2] -= move_;
    y.map(|h| h - down)
}

fn extruded(segs: Vec<Segment>, from: f64, to: f64) -> Brep {
    let d = Document::default();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    extrude(
        &r,
        &frame,
        Span::new(Length::from_mm(from), Length::from_mm(to)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The sheet: the base `y = 0`, sides up to 1, and the arch, over `z` in `[0, 1]`.
fn sheet() -> Brep {
    sheet_with(&[])
}

/// The sheet with its arch cut at the parameters `seams` (de Casteljau's subdivision, each
/// piece's control heights the arch's blossom and its control points even in `x`): one face
/// of the wall per piece, the same wall.
fn sheet_with(seams: &[f64]) -> Brep {
    let x = |t: f64| -HALF + 2.0 * HALF * t;
    let mut ts = vec![0.0];
    ts.extend_from_slice(seams);
    ts.push(1.0);
    let mut arch: Vec<Segment> = ts
        .windows(2)
        .map(|w| {
            let &[s, t] = w else {
                panic!("a window of two")
            };
            let at =
                |k: f64, abc: [f64; 3]| Point2::new(x(s + (t - s) * k / 3.0), blossom(ARCH, abc));
            cubic(rev([
                at(0.0, [s, s, s]),
                at(1.0, [s, s, t]),
                at(2.0, [s, t, t]),
                at(3.0, [t, t, t]),
            ]))
        })
        .collect();
    arch.reverse();
    let mut segs = vec![
        Segment::line(Point2::new(-HALF, 0.0), Point2::new(HALF, 0.0)),
        Segment::line(Point2::new(HALF, 0.0), Point2::new(HALF, 1.0)),
    ];
    segs.extend(arch);
    segs.push(Segment::line(
        Point2::new(-HALF, 1.0),
        Point2::new(-HALF, 0.0),
    ));
    extruded(segs, 0.0, 1.0)
}

/// The notch: under the arch of heights `y`, down to the chord 0.5 below its ends, over `z`
/// in `[0.5, 1]`.
fn notch_of(width: f64, y: [f64; 4]) -> Brep {
    let x0 = -HALF + 2.0 * HALF * T0;
    let x = |k: usize| x0 + width * k as f64 / 3.0;
    let [y0, y1, y2, y3] = y;
    let arch = [(0, y0), (1, y1), (2, y2), (3, y3)].map(|(k, y)| Point2::new(x(k), y));
    let (lo0, lo1) = (Point2::new(x(0), y[0] - 0.5), Point2::new(x(3), y[3] - 0.5));
    extruded(
        vec![
            Segment::line(lo0, lo1),
            Segment::line(lo1, arch[3]),
            cubic(rev(arch)),
            Segment::line(arch[0], lo0),
        ],
        0.5,
        1.0,
    )
}

/// Whether the skin between the sheet's arch and a notch pulled under it is material: the
/// point halfway down `gap` below the arch, at the notch's mid-width and `z = 0.75`.
fn skin_is_material(c: &Brep, gap: f64) -> bool {
    let x = -HALF + 2.0 * HALF * T0 + 0.5 * WIDTH;
    let t = (x + HALF) / (2.0 * HALF);
    let p = Point3::new(x, blossom(ARCH, [t, t, t]) - 0.5 * gap, 0.75);
    match classify_point(c, p, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => r != RegionId::OUTSIDE,
        other => panic!("{other:?} at {p:?}"),
    }
}

fn mean(y: [f64; 4]) -> f64 {
    y.iter().sum::<f64>() / 4.0
}

/// The notch's volume: its depth 0.5 times the area between its arch and its chord.
fn notch_volume_of(width: f64, y: [f64; 4]) -> f64 {
    0.5 * width * (mean(y) - (y[0] + y[3]) / 2.0 + 0.5)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn notch_heights(move_: f64, down: f64) -> [f64; 4] {
    notch_heights_of(WIDTH, move_, down)
}

fn notch(y: [f64; 4]) -> Brep {
    notch_of(WIDTH, y)
}

fn notch_volume(y: [f64; 4]) -> f64 {
    notch_volume_of(WIDTH, y)
}

/// The sheet less the notch under `proofs`, checked Full clean.
fn cut(a: &Brep, b: &Brep, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = boolean(a, b, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
        .body;
    let report = scx_check::check(&r, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{proofs:?}: {:?}", report.list);
    r
}

#[test]
fn a_notch_whose_top_is_a_refit_of_the_sheets_spline_wall_is_cut() {
    let (a, y) = (sheet(), notch_heights(MOVE, 0.0));
    let b = notch(y);
    let whole = 2.0 * HALF * mean(ARCH);
    assert!((volume(&a) - whole).abs() <= 1e-9, "{}", volume(&a));
    assert!(
        (volume(&b) - notch_volume(y)).abs() <= 1e-12,
        "{}",
        volume(&b)
    );
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let c = cut(&a, &b, proofs);
        let want = whole - notch_volume(y);
        assert!(
            (volume(&c) - want).abs() <= 1e-7,
            "{proofs:?}: {} vs {want}",
            volume(&c)
        );
        // The volumes of the two cases agree (lowering the notch translates it), so the skin
        // a tenth of a micron under the arch is read directly: air here.
        assert!(!skin_is_material(&c, 1e-4), "{proofs:?}");
    }
}

#[test]
fn a_notch_a_tenth_of_a_micron_under_the_wall_leaves_the_skin() {
    let (a, y) = (sheet(), notch_heights(MOVE, 1e-4));
    let b = notch(y);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let c = cut(&a, &b, proofs);
        let want = 2.0 * HALF * mean(ARCH) - notch_volume(y);
        assert!(
            (volume(&c) - want).abs() <= 1e-7,
            "{proofs:?}: {} vs {want}",
            volume(&c)
        );
        assert!(skin_is_material(&c, 1e-4), "{proofs:?}");
    }
}

/// The record's shape (SolidCraft's sheet is folded, its wall two faces with a seam): the
/// sheet's wall cut into two faces at a seam inside the notch, at its middle and a hair
/// (1e-2) from its end. Each of the wall's faces shares a region with the notch's top, the
/// seam's edge a side of both regions and inside the top. The volume is the uncut sheet's
/// less the notch's: the subdivision keeps the wall.
#[test]
fn a_notch_across_a_seam_of_the_refit_wall_is_cut() {
    cut_across_seams(&[WIDTH / 2.0, WIDTH - 1e-2]);
}

/// The same with the seam where the general search halved the shared region without end
/// (PF6628): the notch's top bends about the wall by `3e-8 s (1 - s) (1 - 2 s)`, whose slope
/// is zero along the line `s = 0.2113`, `0.1057` from the notch's start, and a seam just before
/// it leaves that line of critical points at the piece's side. `0.1` took 10 s and `0.105`
/// gave no answer in 60 s; the shared region is now asked for before the search.
#[test]
fn a_seam_beside_a_line_of_critical_points_is_cut() {
    cut_across_seams(&[0.1, 0.105]);
}

/// Cuts the notch from the sheet whose wall has a seam at each of `seams` from the notch's
/// start in turn, in both modes: Full clean, the uncut sheet's volume less the notch's.
fn cut_across_seams(seams: &[f64]) {
    let y = notch_heights(MOVE, 0.0);
    let b = notch(y);
    let whole = 2.0 * HALF * mean(ARCH);
    for &along in seams {
        let a = sheet_with(&[T0 + along / (2.0 * HALF)]);
        assert_eq!(a.faces().len(), 7, "the wall is two faces");
        assert!(
            (volume(&a) - whole).abs() <= 1e-9,
            "{along}: {}",
            volume(&a)
        );
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let c = cut(&a, &b, proofs);
            let want = whole - notch_volume(y);
            assert!(
                (volume(&c) - want).abs() <= 1e-7,
                "{along} {proofs:?}: {} vs {want}",
                volume(&c)
            );
        }
    }
}

/// The record's notch (PF6533): its bottom is a half circle on the chord of its top's ends,
/// so its rim's arc ends at the corner under the wall, `1e-9` off it, and leaves it steeply.
/// Under Prove the rim met the wall at a point of the wall far along from its own end, and the
/// corner's vertex recorded that distance (`0.0325` in the record, over the check's limit).
/// Every vertex of the cut must stand within the resolution's coincidence of its faces: none
/// records more than the two walls' own `1e-8` and the rounding of the two fits. The notch's
/// volume is its depth 0.5 times the half disc on the chord and the arch's rise over it.
#[test]
fn a_round_notch_whose_corners_end_under_the_refit_wall_records_no_wide_vertex() {
    let y = notch_heights(MOVE, 1e-9);
    let x0 = -HALF + 2.0 * HALF * T0;
    let at = |k: usize| Point2::new(x0 + WIDTH * k as f64 / 3.0, y[k]);
    let (p, q) = (at(0), at(3));
    let centre = Point2::new((p.x + q.x) / 2.0, (p.y + q.y) / 2.0);
    let b = extruded(
        vec![
            Segment::arc(centre, p, q, Sense::Forward),
            cubic(rev([p, at(1), at(2), q])),
        ],
        0.5,
        1.0,
    );
    let half_disc = std::f64::consts::PI * (q - p).length_squared() / 8.0;
    let cut_out = 0.5 * (half_disc + WIDTH * (mean(y) - (y[0] + y[3]) / 2.0));
    assert!((volume(&b) - cut_out).abs() <= 1e-9, "{}", volume(&b));
    let a = sheet();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let c = cut(&a, &b, proofs);
        let want = 2.0 * HALF * mean(ARCH) - cut_out;
        assert!(
            (volume(&c) - want).abs() <= 1e-7,
            "{proofs:?}: {} vs {want}",
            volume(&c)
        );
        for v in c.vertices() {
            let acc = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
            assert!(acc <= 1e-5, "{proofs:?}: {:?} records {acc:e}", v.point());
        }
    }
}

/// PF6815: a wider notch across a seam of the wall, where the two fits' slopes at the seam agree
/// too well to read as crossing (their difference there, `3e-8 (1 - 6 u + 6 u^2) / width`, `u`
/// the seam's part of the width, is under 1e-9), so the 1e-9 film between them is read as a
/// wall of the sheet alone and must be proved no wall at all. No closed form bounds two nets:
/// it is proved between the pieces the cut makes one place.
#[test]
fn a_notch_across_a_seam_where_the_two_fits_run_level_is_cut() {
    for (width, along) in [(2.0, 1.6), (20.0, 12.0), (20.0, 16.0)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            film_is_cut(width, along, 0.0, proofs);
        }
    }
}

/// The same with the whole notch up to 9.9e-6 under the wall: a skin under the resolution, gone
/// with the notch, on a wall of one face and across its seam. From half the resolution on, a
/// side of one reading was not taken as lying on the other, and the cut was refused.
#[test]
fn a_notch_just_under_the_resolution_below_a_seamed_wall_takes_the_skin() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (along, down) in [(0.0, 6e-6), (1.4, 5e-6), (1.6, 6e-6), (1.6, 9.9e-6)] {
            film_is_cut(2.0, along, down, proofs);
        }
    }
}

/// The other side of the threshold: a skin of 1.01e-5, just past the resolution, stays.
#[test]
fn a_notch_just_past_the_resolution_below_a_seamed_wall_leaves_the_skin() {
    let (a, y) = (seamed(1.6), notch_heights_of(2.0, MOVE, 1.01e-5));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let c = cut(&a, &notch_of(2.0, y), proofs);
        let off = volume(&c) - (2.0 * HALF * mean(ARCH) - notch_volume_of(2.0, y));
        assert!(off.abs() < 1e-9, "{proofs:?}: {off}");
    }
}

/// The sheet with a seam `along` from the notch's start, or with none at 0.
fn seamed(along: f64) -> Brep {
    if along == 0.0 {
        sheet_with(&[])
    } else {
        sheet_with(&[T0 + along / (2.0 * HALF)])
    }
}

/// Cuts the notch `width` wide and `down` under the wall from the sheet with a seam `along` from
/// the notch's start: Full clean, and the volume the sheet's less the notch's, less the
/// skin (`down` deep over the notch's 0.5 of depth), gone with it. The two fits part by `1e-8`.
fn film_is_cut(width: f64, along: f64, down: f64, proofs: Proofs) {
    let a = seamed(along);
    let y = notch_heights_of(width, MOVE, down);
    let c = cut(&a, &notch_of(width, y), proofs);
    let want = 2.0 * HALF * mean(ARCH) - notch_volume_of(width, y);
    let off = volume(&c) - want + 0.5 * width * down;
    assert!(
        off.abs() <= 0.5 * width * 1e-8 + 1e-9,
        "{width} {along} {down} {proofs:?}: {off}"
    );
}
