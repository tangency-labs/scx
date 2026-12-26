// Written for solidcorex. Apache-2.0.
//! A rod (radius 2) under a block's top, its top ruling (the seam) a hair under the top at its
//! near cap and rising along it (PF3393): subtracted, the pin cuts the slot exactly every way.
//! Where the seam starts within the zone under the top and rises past it, the wall between the
//! seam and the top is under the resolution up to where the seam crosses the top: it is pinched
//! to an edge of four fins there, named and recorded (Brett 12-12), and past it the slot is cut
//! exactly. Started the zone or more under the top, the wall is built as it stands, with no
//! warning. Refused `Defect(Trace)` and `Unsupported(LoopSense)` before PF3393, and
//! `ThinnerThanResolution` for a seam a hair less than the zone under the top.
//!
//! United and intersected (PF3958), the rod's bump over the top, under the zone high, is one
//! strip with the top, and the bump goes in either operand order (Brett 12-12): united, it
//! is left out; intersected, the void the top's cut would leave is filled, the rod's face left
//! where it stands (as a dent is, PF3875); named and recorded both ways.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 2.0;

/// The volume read to a relative accuracy of `ACCURACY`.
const ACCURACY: f64 = 1e-11;

fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(ACCURACY).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

/// The block `[0, l + 10] x [0, 20] x [0, 10]` and the rod `l` long from x = 5 whose seam
/// stands `d0` over the top at its near cap and rises `rise` over its length.
fn case(l: f64, d0: f64, rise: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let blk = block(
        &Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [
            Length::from_mm(l + 10.0),
            Length::from_mm(20.0),
            Length::from_mm(10.0),
        ],
        &doc,
    )
    .unwrap()
    .body;
    let t = rise / l;
    let rod = cylinder(
        &Frame::new(
            Point3::new(5.0, 10.0, 10.0 - R + d0),
            Vec3::new(1.0, 0.0, t),
            Vec3::new(-t, 0.0, 1.0),
        )
        .unwrap(),
        Length::from_mm(R),
        Length::from_mm(l),
        &doc,
    )
    .unwrap()
    .body;
    (blk, rod)
}

/// What the subtraction takes from the block: the rod less the segments of it over the top,
/// summed along it (the seam `d0 + rise x` over the top at `x` of its length).
fn taken(l: f64, d0: f64, rise: f64) -> f64 {
    let segment = |h: f64| {
        if h <= 0.0 {
            return 0.0;
        }
        let c = R - h;
        R * R * scx_num::fmath::acos(c / R) - c * (R * R - c * c).sqrt()
    };
    let n = 20_000;
    let above: f64 = (0..n)
        .map(|i| segment(d0 + rise * (f64::from(i) + 0.5) / f64::from(n)))
        .sum::<f64>()
        * l
        / f64::from(n);
    PI * R * R * l - above
}

/// The subtraction, held to the contract with `contacts` and Full-check clean, and what it
/// took from the block.
fn subtract(l: f64, d0: f64, rise: f64, contacts: Contacts, tag: &str) -> (Done<NoItems>, f64) {
    let (blk, rod) = case(l, d0, rise);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(&blk, &rod, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    scx_check::contract(&got.body, &mut cx, contacts)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    let found = scx_check::check(&got.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag}: Full {:?} {:?}",
        found.list,
        found.undecided
    );
    let lost = volume(&blk) - volume(&got.body);
    (got, lost)
}

fn four_fins(d: &Done<NoItems>) -> usize {
    d.body.edges().filter(|e| e.fins().len() == 4).count()
}

/// The seam within the zone under the top at its near cap and past it over the top further on
/// (refused `Defect(Trace)` before PF3393: the cycle walk read the slot's end, where an
/// ellipse's branch leaves its vertex square to the seam, as a lens touch by the ellipse's
/// curvature there; and `ThinnerThanResolution` a hair under the zone, the wall's bend along the
/// seam read with the directions' rounding added to its square). Once TT4 kept the
/// curvatures from ordering curves square to each other, the walk went on to `Defect(Seeds)` on
/// the rod's face, the seam's halves still read as a touch (PF3420). Pinched to an edge of four
/// fins where the wall is, named and recorded, the slot cut past it.
#[test]
fn a_rod_rising_through_a_blocks_top_from_within_the_zone_under_it_is_pinched_then_cut() {
    for (l, d0, rise) in [
        (10.0, -9e-6, 2e-5),
        (10.0, -5e-6, 1.6e-5),
        (10.0, -5e-6, 3e-5),
        (10.0, -1e-6, 4e-5),
        (10.0, -9.999e-6, 1.5e-5),
        (10.0, -3e-6, 1.5e-5),
        (10.0, -1e-7, 1.2e-5),
        (10.0, -8e-6, 2e-5),
        (100.0, -9e-6, 1.95e-5),
        (100.0, -5e-6, 1.6e-5),
        (100.0, -5e-6, 2e-4),
        (100.0, -9.99e-6, 2e-5),
    ] {
        let tag = format!("l {l} d0 {d0} rise {rise}");
        let (got, lost) = subtract(l, d0, rise, Contacts::Radial, &tag);
        assert_eq!(four_fins(&got), 1, "{tag}: the pinch");
        crate::x::removal_recorded(&got, 0.0, &tag);
        let bound = crate::x::removed_bound(&got);
        let want = taken(l, d0, rise);
        assert!(
            (lost - want).abs() <= bound,
            "{tag}: lost {lost}, want {want}, bound {bound}"
        );
    }
}

/// The seam the zone or more under the top at its near cap and rising through it: the wall is
/// built as it stands, the slot cut exactly with no warning (refused `Unsupported(LoopSense)`
/// and `Defect(Trace)` before PF3393).
#[test]
fn a_rod_rising_through_a_blocks_top_from_the_zone_under_it_or_more_is_cut_exactly() {
    for (l, d0, rise) in [
        (10.0, -1.05e-5, 1.5e-5),
        (10.0, -1e-5, 1.5e-5),
        (10.0, -1e-5, 1.2e-5),
        (10.0, -1e-5, 3e-5),
        (10.0, -1.1e-5, 1.5e-5),
        (10.0, -1.1e-5, 3e-5),
        (10.0, -2e-5, 1e-4),
        (100.0, -1.05e-5, 1.5e-5),
        (100.0, -1.1e-5, 2e-5),
        (100.0, -1.00001e-5, 3e-5),
    ] {
        let tag = format!("l {l} d0 {d0} rise {rise}");
        let (got, lost) = subtract(l, d0, rise, Contacts::Refused, &tag);
        assert_eq!(four_fins(&got), 0, "{tag}");
        assert!(
            got.report.warnings.is_empty(),
            "{tag}: {:?}",
            got.report.warnings
        );
        assert!(got.body.removed().is_empty(), "{tag}: a record");
        let want = taken(l, d0, rise);
        let whole = (l + 10.0) * 200.0;
        assert!(
            (lost - want).abs() <= 4.0 * ACCURACY * whole,
            "{tag}: lost {lost}, want {want}"
        );
    }
}

/// `d` names only removals `how`, and records them, besides the splice's retry
/// (`Sampled { owed: ScxRetry }`) where `retry`, and what a record's amount owes
/// (`FilmLocal`, PF7597) exactly where one owes it.
fn removed_as(d: &Done<NoItems>, how: Removal, retry: bool, tag: &str) {
    let sampled = WarningKind::Sampled {
        owed: Owed::ScxRetry,
    };
    let film = WarningKind::Sampled {
        owed: Owed::FilmLocal,
    };
    assert_eq!(
        d.report.warnings.iter().any(|w| w.kind == sampled),
        retry,
        "{tag}: {:?}",
        d.report.warnings
    );
    assert!(
        d.report
            .warnings
            .iter()
            .all(|w| [WarningKind::FeatureRemoved { how }, sampled, film].contains(&w.kind)),
        "{tag}: {:?}",
        d.report.warnings
    );
    let owes = d.body.removed().iter();
    let owes: Vec<_> = owes.filter_map(|r| r.owed).collect();
    assert!(
        owes.iter().all(|&o| o == Owed::FilmLocal),
        "{tag}: {owes:?}"
    );
    assert_eq!(
        d.report.warnings.iter().any(|w| w.kind == film),
        !owes.is_empty(),
        "{tag}: {:?}",
        d.report.warnings
    );
    assert!(
        d.body.removed().iter().all(|r| r.how == how),
        "{tag}: records"
    );
    crate::x::removal_recorded(d, 0.0, tag);
}

/// `a op b`, held to the contract and Full-check clean, and its volume.
fn op_of(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> (Done<NoItems>, f64) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    scx_check::contract(&got.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    let found = scx_check::check(&got.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{tag}: Full {:?} {:?}",
        found.list,
        found.undecided
    );
    let v = volume(&got.body);
    (got, v)
}

/// The seam the zone or more under the top at its near cap, its far end a hair over it: the
/// rod's bump over the top, under the zone high, and the top's piece under it are one strip
/// (PF3958). Intersected, either order keeps the rod's face whole, the bump's void filled
/// and recorded closed, the rod's seam spliced on a retry, `Sampled { owed: ScxRetry }`, as
/// main's rod with block was (that order filled it unnamed; block with rod cut it, 4 faces). United, either order keeps the top's piece and names and
/// records the bump it leaves out (block with rod left it out with no warning; rod with block
/// kept it, its volume unread).
#[test]
fn a_rods_bump_under_the_zone_over_a_blocks_top_reads_alike_both_ways() {
    for (l, d0, rise) in [
        (10.0, -1.1e-5, 1.5e-5),
        (10.0, -1e-5, 1.5e-5),
        (100.0, -1.1e-5, 1.5e-5),
    ] {
        let (blk, rod) = case(l, d0, rise);
        let (vb, vr, tk) = (volume(&blk), volume(&rod), taken(l, d0, rise));
        assert!(vr - tk > 0.0, "a bump");
        // The bump over the top, `H = d0 + rise` high at the far cap: the segment of height
        // `h` is `(4/3) sqrt(2 R) h^(3/2)` to first order, an upper bound, summed along the
        // rod as `h` rises from 0, `(16/15) H^(5/2) l / rise` for `R = 2` (L10 2.2756e-8,
        // L100 2.2756e-7 at H = 4e-6). Each record's bound covers it.
        let high = d0 + rise;
        let bump = 16.0 / 15.0 * (high * high * high.sqrt()) * l / rise;
        assert!(
            (PI * R * R * l - tk - bump).abs() <= 0.01 * bump,
            "the bump, summed {} vs {bump}",
            PI * R * R * l - tk
        );
        let whole = (l + 10.0) * 200.0;
        for (a, b, way) in [(&blk, &rod, "block, rod"), (&rod, &blk, "rod, block")] {
            let tag = format!("l {l} d0 {d0} rise {rise} {way}");
            let (got, v) = op_of(a, b, BooleanOp::Intersect, &format!("{tag} int"));
            removed_as(&got, Removal::Closed, true, &tag);
            assert_eq!(got.body.faces().count(), 3, "{tag}: int faces");
            let bound = crate::x::removed_bound(&got);
            assert!(bound >= bump, "{tag}: int bound {bound} < bump {bump}");
            assert!(
                (v - tk).abs() <= bound,
                "{tag}: int {v}, want {tk}, bound {bound}"
            );
            assert!(
                (v - vr).abs() <= 4.0 * ACCURACY * whole,
                "{tag}: the rod, {v}"
            );
            let (got, v) = op_of(a, b, BooleanOp::Union, &format!("{tag} uni"));
            removed_as(&got, Removal::Opened, false, &tag);
            assert_eq!(got.body.faces().count(), 6, "{tag}: uni faces");
            let (want, bound) = (vb + vr - tk, crate::x::removed_bound(&got));
            assert!(bound >= bump, "{tag}: uni bound {bound} < bump {bump}");
            assert!(
                (v - want).abs() <= bound,
                "{tag}: uni {v}, want {want}, bound {bound}"
            );
            assert!(
                (v - vb).abs() <= 4.0 * ACCURACY * whole,
                "{tag}: the block, {v}"
            );
        }
    }
}
