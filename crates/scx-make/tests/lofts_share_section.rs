// Written for solidcorex. Apache-2.0.
//! Two lofts stacked on one section and joined: a straight edge of that section is a side of a
//! twisted wall of each, held alike by both nets, at two degrees, or whole by one and in two
//! parts by the other.
//!
//! **Truth.** Each section is the quadrilateral `(a, 0) (16, 0) (16, 8) (8, 8)`, of area
//! `4 (24 - a)`, with a half disc of radius 4 on its top edge where it is round. `a` runs
//! linearly from section to section, so the volumes are closed forms.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Class, Contacts, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The height of each loft.
const HIGH: f64 = 4.0;
/// `a` on the three sections, bottom up.
const FOOT: [f64; 3] = [-4.0, 0.0, 2.0];
/// A union whose shared side is cut to pieces along the wall takes more units than this: the
/// search leaves a curve undecided past this many pieces.
const PIECES: u64 = 1 << 15;

/// The outline of one loft: `Round` has the half disc on top, whose degree every wall then takes,
/// `Flat` has none, and `Halved` is `Round` with its slanted edge in two pieces.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Drawn {
    Round,
    Flat,
    Halved,
}

/// Section `k`, every length times `scale`.
fn section(k: usize, drawn: Drawn, scale: f64) -> Section {
    let p = |x: f64, y: f64| Point2::new(scale * x, scale * y);
    let [a, b, c, d] = [p(FOOT[k], 0.0), p(16.0, 0.0), p(16.0, 8.0), p(8.0, 8.0)];
    let mut edges = vec![Segment::line(a, b), Segment::line(b, c)];
    edges.push(match drawn {
        Drawn::Flat => Segment::line(c, d),
        _ => Segment::arc(p(12.0, 8.0), c, d, Sense::Forward),
    });
    if drawn == Drawn::Halved {
        let m = p(0.5 * (FOOT[k] + 8.0), 4.0);
        edges.extend([Segment::line(d, m), Segment::line(m, a)]);
    } else {
        edges.push(Segment::line(d, a));
    }
    let z = scale * HIGH * [0.0, 1.0, 2.0][k];
    let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(at, edges)
}

/// The union of the two lofts, `low` under `high`, in both modes: one sound solid of their
/// volumes together, its shared side never cut to pieces.
fn joined(low: Drawn, high: Drawn, scale: f64) {
    let (doc, stop) = (Document::default(), Stop::new());
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{high:?} on {low:?}, times {scale}, {proofs:?}");
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let [a, b] = [(0, low), (1, high)].map(|(k, drawn)| {
            let sections = [k, k + 1].map(|k| section(k, drawn, scale));
            loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                .unwrap()
                .body
        });
        let done = boolean(&a, &b, BooleanOp::Union, cx).unwrap();
        let work = done.report.work;
        assert!(work < PIECES, "{what}: {work} units");
        scx_check::contract(&done.body, cx, Contacts::Refused).unwrap();
        let r = scx_check::check(&done.body, cx, Scope::Full).unwrap();
        assert!(
            r.list.is_empty() && r.undecided.is_empty() && r.class == Class::Solid,
            "{what}: {r:?}"
        );
        let (tight, all) = (RelAccuracy::new(1e-11).unwrap(), &mut Budget::unlimited());
        let got = volume(&done.body, tight, &mut Scratch::new(), all, &stop).unwrap();
        let slab = |k: usize, drawn: Drawn| {
            let disc = if drawn == Drawn::Flat { 0.0 } else { 8.0 * PI };
            HIGH * (4.0 * (24.0 - 0.5 * (FOOT[k] + FOOT[k + 1])) + disc)
        };
        let truth = scale * scale * scale * (slab(0, low) + slab(1, high));
        assert!(
            (got.value - truth).abs() <= 1e-9 * truth,
            "{what}: {} {truth}",
            got.value
        );
    }
}

/// Each in lengths held exactly, and in lengths rounded in their last place: the walls' control
/// points along the side then step along it exactly, or do not.
#[test]
fn two_lofts_on_one_section_join_without_a_search_along_their_shared_edge() {
    use Drawn::{Flat, Halved, Round};
    for (low, high) in [(Round, Round), (Round, Flat), (Flat, Round)] {
        joined(low, high, 1.0);
        joined(low, high, 1.0 / 0.7);
    }
    joined(Round, Halved, 1.0);
    joined(Halved, Round, 1.0);
}
