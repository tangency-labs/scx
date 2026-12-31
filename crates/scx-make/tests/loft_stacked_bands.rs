// Written for solidcorex. Apache-2.0.
//! PF3608 (SolidCraft's #737 and #756 fin joins): two lofted bands stacked on one section
//! plane, oblique to the axes. The lower band is thin (0.6 along the normal) and its top
//! section is started at another point of the outline than its bottom, so its rulings lean
//! along the outline; the upper band starts from the same outline, started at another point
//! again. The section is a long thin ellipse (a fin's), so near its ends the two walls leave
//! the shared rim nearly in line. The bands meet only along that rim: their union is the two
//! solids joined across the shared section, its volume the sum of theirs.
//!
//! The Boolean used to trace the two walls against each other and refuse the near-tangent run
//! along the rim (`SsiPair` `Unresolved` near the ends). `tangent_along::stands_clear` proves
//! the pair meets only along the rim, now that it bounds the other wall's reach past the
//! plane by its patches' control points: the boxes of an oblique wall's pieces reach past
//! the plane by the wall's slant.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

type Cubic = [(f64, f64); 4];

/// The ellipse of half axes `a` and `b` as four cubic quarters, started `t` of the way into
/// quarter `k` (the start split off and moved to the end).
fn outline(a: f64, b: f64, k: usize, t: f64) -> Vec<Cubic> {
    let c = 0.552_284_749_830_793_6;
    let quarters: Vec<Cubic> = (0..4)
        .map(|i| {
            let (sx, sy) = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)][i];
            let p = [(a, 0.0), (a, c * b), (c * a, b), (0.0, b)];
            // Quarters 0 and 2 run from the x axis to the y axis, 1 and 3 back.
            let p = if i % 2 == 0 {
                p
            } else {
                [p[3], p[2], p[1], p[0]]
            };
            p.map(|(x, y)| (sx * x, sy * y))
        })
        .collect();
    if t == 0.0 {
        return (0..4).map(|i| quarters[(k + i) % 4]).collect();
    }
    let s = quarters[k];
    let l = |p: (f64, f64), q: (f64, f64)| (p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1));
    let (a1, b1, c1) = (l(s[0], s[1]), l(s[1], s[2]), l(s[2], s[3]));
    let (a2, b2) = (l(a1, b1), l(b1, c1));
    let m = l(a2, b2);
    let mut out = vec![[m, b2, c1, s[3]]];
    out.extend((1..4).map(|i| quarters[(k + i) % 4]));
    out.push([s[0], a1, a2, m]);
    out
}

/// The section `outline` on the plane `h` along the normal `(0, 0.5735, 0.8192)` (the fin's).
fn section(h: f64, outline: &[Cubic]) -> Section {
    let n = Vec3::new(0.0, 0.573_462_075_906_886_2, 0.819_232_108_438_484_5);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0) + n * h,
        n,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let segments: Vec<Segment> = outline
        .iter()
        .map(|c| {
            let p = |i: usize| Point2::new(c[i].0, c[i].1);
            Segment::cubic(p(0), p(1), p(2), p(3))
        })
        .collect();
    let joins = vec![true; segments.len()];
    Section::new(frame, segments).with_joins(joins)
}

fn band(doc: Document, lo: (f64, &[Cubic]), hi: (f64, &[Cubic])) -> Brep {
    loft(
        &[section(lo.0, lo.1), section(hi.0, hi.1)],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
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

/// Joins the band of width `w` under the band on its top section, `top` and `bottom` the
/// (quarter, fraction) where the lower band's top and the upper band's bottom start (the lower
/// band's bottom starts at the outline's end), and checks the union: the two solids joined
/// across the section, clean under the Full check.
fn joins_across(w: f64, top: (usize, f64), bottom: (usize, f64)) {
    let doc = Document::default();
    let lower = band(
        doc,
        (0.0, &outline(55.0, 1.1 * w, 0, 0.0)),
        (0.6, &outline(50.0, w, top.0, top.1)),
    );
    let upper = band(
        doc,
        (0.6, &outline(50.0, w, bottom.0, bottom.1)),
        (20.0, &outline(40.0, 0.8 * w, bottom.0, bottom.1)),
    );
    let want = volume(&lower) + volume(&upper);
    let got = boolean(
        &lower,
        &upper,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{w} {top:?} {bottom:?}: {e}"))
    .body;
    let v = volume(&got);
    assert!(
        (v - want).abs() <= 1e-7 * want,
        "{w} {top:?} {bottom:?}: volume {v} vs {want}"
    );
    // The shared section goes: the lower band's top and the upper band's bottom.
    assert_eq!(got.faces().len(), 4, "{w} {top:?} {bottom:?}");
    let found =
        scx_check::check(&got, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{w} {top:?} {bottom:?}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

#[test]
fn two_lofted_bands_on_one_oblique_section_join_across_it() {
    for (top, bottom) in [
        ((0, 0.02), (0, 0.04)),
        ((3, 0.98), (0, 0.02)),
        ((0, 0.0), (0, 0.03)),
    ] {
        joins_across(1.5, top, bottom);
    }
}

/// PF3699: a thinner fin, its two seams far apart along the shared rim. Near the lower band's
/// seam the two walls leave the rim nearly in line and no band along the rim is proved; the
/// Full check used to ask the general intersector there and leave the pair undecided
/// (`SsiRefused` `Unresolved`). The lower wall's rim row lies in the section plane, its far
/// row 0.6 below, and the upper wall lies beyond the plane, so every common point lies in a
/// thin strip beside the lower wall's boundary: the pair meets only along the rim
/// (`side::meets_near_sides_only`, "Beyond a rim's plane").
#[test]
fn thin_fin_with_seams_apart_checks_clean() {
    joins_across(0.6, (0, 0.1), (0, 0.3));
}
