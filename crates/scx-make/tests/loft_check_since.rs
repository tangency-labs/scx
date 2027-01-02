// Written for solidcorex. Apache-2.0.
//! A small feature on a large lofted body, checked as an edit of the body it started from
//! (row `PF2822`): a twenty-four-sided section lofted through ten stations (twenty-four
//! NURBS walls, as SolidCraft's fuselages are), then a block subtracted from one wall.
//! `check_since` under `Scope::Feature` asks the gaps of the edges the cut made or moved
//! alone, and finds what plain `Scope::Feature` finds, at a fraction of its work; `check_edit`
//! asks the same gaps and no face pair, plain `Scope::Feature`'s findings for less.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Finding, Findings, Scope};
use scx_make::block;
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The station at `z`: a 24-gon of radius `r` about `(0, y)`.
fn station(z: f64, r: f64, y: f64) -> Section {
    let n = 24;
    let p: Vec<Point2> = (0..n)
        .map(|i| {
            let a = 2.0 * PI * f64::from(i) / f64::from(n);
            Point2::new(r * fmath::cos(a), y + r * fmath::sin(a))
        })
        .collect();
    let segments = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Section::new(frame, segments)
}

/// The fuselage: ten stations along z, swelling and rising in the middle.
pub(crate) fn fuselage() -> Brep {
    fuselage_of(10)
}

/// The fuselage through `n` stations.
pub(crate) fn fuselage_of(n: u32) -> Brep {
    let sections: Vec<Section> = (0..n)
        .map(|i| {
            let s = f64::from(i) / f64::from(n - 1);
            station(
                100.0 * s,
                4.0 + 6.0 * fmath::sin(PI * s),
                2.0 * fmath::sin(PI * s),
            )
        })
        .collect();
    let how = Loft::new(LoftRules::as_saved()).with_ends(LoftEnd::Free, LoftEnd::Free);
    loft(
        &sections,
        &how,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The fuselage with a 3 x 3 x 6 block cut from its +x side at mid length.
pub(crate) fn cut(base: &Brep) -> Brep {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(7.0, -1.5, 47.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    let tool = block(
        &at,
        [mm(6.0), mm(3.0), mm(6.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(base, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

pub(crate) fn checked(b: &Brep, base: Option<&Brep>) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match base {
        Some(base) => scx_check::check_since(b, base, None, &[], &mut cx, Scope::Feature),
        None => scx_check::check(b, &mut cx, Scope::Feature),
    }
    .unwrap()
}

/// `check_edit` of `b` as an edit of `base` under `Scope::Feature`: SolidCraft's call.
pub(crate) fn edited(b: &Brep, base: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check_edit(b, base, None, &mut cx, Scope::Feature).unwrap()
}

/// Every finding but the face pairs', which plain `Feature` does not ask.
fn not_pairs(f: &Findings) -> Vec<Finding> {
    f.list
        .iter()
        .filter(|x| !matches!(x, Finding::FacesCross { .. } | Finding::ShellsTouch { .. }))
        .copied()
        .collect()
}

#[test]
fn a_cut_in_a_lofted_body_asks_the_gaps_of_its_own_edges() {
    let base = fuselage();
    assert!(base.faces().count() >= 24);
    let b = cut(&base);
    assert!(b.faces().count() > base.faces().count());
    let since = b.changed_since(&base).unwrap();
    let asked: BTreeSet<EdgeId> = b.edges_since(&base, &since).into_iter().collect();
    // The cut's own edges are asked; most of the body's are not.
    assert!(since.edges.iter().all(|e| asked.contains(e)));
    assert!(
        asked.len() * 3 < b.edges().count(),
        "{} of {}",
        asked.len(),
        b.edges().count()
    );
    let (plain, scoped) = (checked(&b, None), checked(&b, Some(&base)));
    assert_eq!(not_pairs(&scoped), not_pairs(&plain));
    assert!(not_pairs(&plain).is_empty(), "{:?}", plain.list);
    // Against the empty body every edge and pair is new: the check before row PF2822.
    let empty = scx_brep::Draft::new()
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let every = checked(&b, Some(&empty));
    assert_eq!(every.list, scoped.list);
    assert!(
        scoped.spent.work < every.spent.work,
        "{} vs {}",
        scoped.spent.work,
        every.spent.work
    );
}

/// SolidCraft's per-feature call (`check_edit` under `Scope::Feature`, the body before the
/// feature as `base`): plain `Feature`'s findings, no face pair asked, the gaps of the cut's
/// edges alone, so less work than plain `Feature` and than `check_since`.
#[test]
fn a_cut_in_a_lofted_body_checked_as_an_edit_is_plain_feature_for_less() {
    let base = fuselage();
    let b = cut(&base);
    let (plain, edit, since) = (
        checked(&b, None),
        edited(&b, &base),
        checked(&b, Some(&base)),
    );
    assert_eq!(edit.list, plain.list);
    assert_eq!(edit.undecided, plain.undecided);
    assert!(
        edit.spent.work < plain.spent.work,
        "{} vs {}",
        edit.spent.work,
        plain.spent.work
    );
    assert!(edit.spent.work < since.spent.work);
}
