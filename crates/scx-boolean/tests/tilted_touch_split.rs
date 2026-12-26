// Written for solidcorex. Apache-2.0.
//! A hole tilted a hair into or away from a block's side, where untilted it would touch the
//! side along a line and part the block in two (PF3189, linemeet-review-1 p10).
//!
//! A block 31 x 29 x 10 less a disc of radius 25 about (18.5, 4), tangent to the back side
//! y = 29 from inside, cut through: two posts meeting only along the line x = 18.5, y = 29.
//! Tilted by `t` radians about x, the hole's tangent ruling leans off the side by at most `t`
//! times the block's height plus the pivot's distance, under the zone: the wall between is
//! thinner than the resolution, so it is gone and named, the two posts built apart (Brett's
//! 12-12 ruling (b); PF7222). It was refused `ThinnerThanResolution` until the dropped strip was
//! proved that thin.
//!
//! Before PF3189 the tilted cut built the two posts apart through an opened mouth, Full not
//! clean: leaning into the side the hole passes the plane, so the wall's piece between the
//! mouth's lines was not read as lying on it and the guard never saw it dropped; leaning
//! away it was read as a lone piece, held only against a lump removed whole. The pin builds
//! the touch and the translated hole as an edge of four fins (valid), the tilt into the side
//! as a body failing its own check (`bug:tilted-touch-cut-fails-check`), and the tilt away as
//! 8 faces (valid).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Done, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let zv = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let x = x - zv * (x.dot(zv) / zv.dot(zv));
    Frame::new(Point3::new(o[0], o[1], o[2]), zv, x).unwrap()
}

fn plate() -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [31.0, 29.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The disc of radius 25 about (18.5, 4) through the plate (z -1 to 11), tilted `t` about x
/// at height `pivot`: its axis is (0, t, 1), so its tangent ruling stands `t (z - pivot)` past
/// the side y = 29 at height `z`.
fn tilted_disc(t: f64, pivot: f64) -> Brep {
    let start = [18.5, 4.0 - t * (pivot + 1.0), -1.0];
    cylinder(
        &frame(start, [0.0, t, 1.0]),
        Length::from_mm(25.0),
        Length::from_mm(12.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The volume is the exact cut's: the touch's, 601.840878850 (the block's part beyond the
/// circle, closed form), less the side's 31 mm times the lean `t (z - pivot)` summed over the
/// height. What the cut leaves out of it lies within the record's bound. The record holds the
/// wall: the strip between the rulings within the zone of the side over the whole height, some
/// 0.045 wide, and its thickness there, the zone. The controls past the zone are the next test's.
#[test]
fn a_hole_tilted_a_hair_at_a_blocks_side_parts_it_and_names_the_wall() {
    let plate = plate();
    // Leaning into the side (passing it over the whole height, or over half of it with the
    // pivot in the middle) and away from it; the largest lean 1.1e-6, a tenth of the zone.
    for (t, pivot) in [
        (1e-7, -1.0),
        (-1e-7, -1.0),
        (1e-7, -11.0),
        (1e-7, 5.0),
        (-1e-7, 5.0),
        (4e-7, 0.0),
        (-4e-7, 0.0),
    ] {
        let tag = format!("t {t:e} pivot {pivot}");
        let got = boolean(
            &plate,
            &tilted_disc(t, pivot),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let b = &got.body;
        assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 2, "{tag}");
        assert!(
            crate::x::removed_named(&got) > 0,
            "{tag}: the wall is named"
        );
        assert_eq!(b.removed().len(), 1, "{tag}: {:?}", b.removed());
        let gone = b.removed()[0];
        // The strip ends on the two rulings that stand within the zone of the side over the
        // whole height: half its width is `(2 R d - d^2)^(1/2)`, `d` the zone and the least
        // lean. The record's area is an upper bound (`Removed::area`): on the hole's wall,
        // the piece dropped where the hole leans away, it is over by the turn of the wall's
        // normal across half the strip.
        let lean = (t * -pivot).min(t * (10.0 - pivot));
        let d = 1e-5 + lean;
        let half = (d * (50.0 - d)).sqrt();
        let strip = 10.0 * 2.0 * half;
        assert!(
            gone.area >= strip * (1.0 - 1e-9) && gone.area <= strip * (1.0 + half / 25.0 + 1e-6),
            "{tag}: area {} for {strip}",
            gone.area
        );
        let thick = gone.bound / gone.area;
        // Leaning away, the strip is on the hole's wall. The block's top and bottom then lean beside it,
        // so the block's other sides, which that wall meets elsewhere, are counted in: 3.6 % more.
        let most = if lean < 0.0 { 1.05e-5 } else { 1e-5 + 1e-11 };
        assert!(
            (1e-5 * (1.0 - 1e-12)..most).contains(&thick),
            "{tag}: {thick:e} thick"
        );
        let r =
            scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
        assert!(r.is_clean(), "{tag}: {:?}", r.list);
        let v = scx_mass::volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = 601.840_878_850 - 31.0 * t * (50.0 - 10.0 * pivot);
        // `want` leaves out the sliver the hole passes the side by, under 1e-7
        assert!(
            (v - want).abs() <= gone.bound + 1e-7,
            "{tag}: volume {v} vs {want}, bound {:e}",
            gone.bound
        );
    }
}

/// PF3258, PF3259: tilted 1e-6 or more about the bottom's pivot (z = -1), the tangent ruling
/// stands `t (z + 1)` past the side or short of it: 1e-6 at the bottom, 1.1e-5 at the top for
/// `t = 1e-6`, so the top is past the zone. That is real geometry (clause (e)), not the
/// touch, and the cut builds the exact body, Full clean: two posts apart leaning in, one body
/// with its wall leaning away. Before, leaning in, the bottom edge read its dip of 1e-6 into
/// the hole as one touch while the side's section was the exact conic, pinching the posts at
/// one vertex (`VertexNotManifold`); leaning away, the side was read as one tangent line over
/// the whole height though it stands 1.1e-5 off at the top (`Defect(LooseSection)`). The
/// volumes are the pin's (ba1011fe0d, the same cut; at 1e-6 into the side its body fails its
/// own check, `bug:tilted-touch-cut-fails-check`, its volume agrees).
#[test]
fn a_hole_tilted_past_the_zone_at_a_blocks_side_builds_the_exact_body() {
    let plate = plate();
    for (t, solids, pin) in [
        (1e-6, 2, 601.839_020_356_559),
        (2e-6, 2, 601.837_163_106_175),
        (-1e-6, 1, 601.842_738_846_887),
        (-2e-6, 1, 601.844_598_836_162),
    ] {
        let got = boolean(
            &plate,
            &tilted_disc(t, -1.0),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_or_else(|e| panic!("t {t:e}: {e:?}"));
        let b = &got.body;
        assert_eq!(
            b.regions().filter(|g| g.is_solid()).count(),
            solids,
            "t {t:e}: solids"
        );
        assert!(b.removed().is_empty(), "t {t:e}: nothing opened");
        let r =
            scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
        assert!(r.is_clean(), "t {t:e}: {:?}", r.list);
        let v = scx_mass::volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - pin).abs() <= 1e-10 * pin,
            "t {t:e}: volume {v} vs the pin's {pin}"
        );
    }
}

/// PF3288: a block 6 x 4 x 10 less a disc of radius 1 about (3, 3), tangent to the side
/// y = 4 at the bottom (pivot z = 0) and leaning away from it, 2e-5 off at the top (1.5e-5
/// at a tilt of 1.5e-6). Tilted, the disc's horizontal section is an ellipse a hair wider than
/// the disc, so at the bottom the side dips about 2e-12 into the hole: a chord of 2e-6, under
/// the tolerance, the same place as the touch. The side's section with the hole is then no
/// section (it misses past the tolerance at the top), and the cut builds one body with its
/// wall, Full clean, at the pin's volume (ba1011fe0d builds it valid). Before, that bottom
/// end, a hair inside the radius, sent the pair to the half-widths, which read one tangent
/// line over the whole height, past the tolerance at the top: `Defect(LooseSection)`.
/// Nothing is opened; the bottom edge's dip into the hole is gone into the touch, past what
/// the operands cannot tell apart and under the resolution, so it is named and recorded
/// (PF3316, the 12-12 point-touch ruling): the one record, within the zone's disc. The touch past
/// that dip is said and not joined (PF7300).
#[test]
fn a_small_hole_tangent_at_a_blocks_bottom_edge_leaning_away_builds_its_wall() {
    let plate = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [6.0, 4.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    for (t, pin) in [(-2e-6, 208.584_073_464_039), (-1.5e-6, 208.584_073_464_067)] {
        let disc = cylinder(
            &frame([3.0, 3.0 - t, -1.0], [0.0, t, 1.0]),
            Length::from_mm(1.0),
            Length::from_mm(12.0 * (1.0 + t * t).sqrt()),
            &Document::default(),
        )
        .unwrap()
        .body;
        let got = boolean(
            &plate,
            &disc,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_or_else(|e| panic!("t {t:e}: {e:?}"));
        let b = &got.body;
        assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "t {t:e}");
        assert_eq!(b.removed().len(), 1, "t {t:e}: the dip's record alone");
        assert!(
            b.removed()[0].area <= std::f64::consts::PI * 1e-10,
            "t {t:e}: {:?}",
            b.removed()
        );
        assert_eq!(
            crate::x::removed_named(&got) + 1,
            got.report.warnings.len(),
            "t {t:e}: {:?}",
            got.report.warnings
        );
        // PF7300: the side is `|t| z` from the hole, within the resolution 1e-5 up to
        // `1e-5 / |t|` (5 and 6.7 of its 10): the wall there is thinner than the resolution, said once.
        let said: Vec<f64> = (got.report.warnings.iter())
            .filter_map(|w| match w.kind {
                WarningKind::TouchNotJoined { at, .. } => Some(at[2].mm()),
                _ => None,
            })
            .collect();
        assert!(
            matches!(said[..], [z] if z >= 0.0 && z <= 1e-5 / -t),
            "t {t:e}: {said:?}"
        );
        assert!(
            crate::x::removed_named(&got) > 0,
            "t {t:e}: the dip is named"
        );
        let r =
            scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
        assert!(r.is_clean(), "t {t:e}: {:?}", r.list);
        let v = scx_mass::volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - pin).abs() <= 1e-10 * pin,
            "t {t:e}: volume {v} vs the pin's {pin}"
        );
    }
}

/// The block 6 x 4 x 10 less a disc of radius 1 about (3, 3) tilted `t` about x at height
/// `pivot`, tangent to the side y = 4 there, z -1 to 11 (tilt-touch-2's r1 family).
fn small_cut(t: f64, pivot: f64) -> Result<Done<NoItems>, BooleanError> {
    let plate = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [6.0, 4.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let disc = cylinder(
        &frame([3.0, 3.0 - t * (pivot + 1.0), -1.0], [0.0, t, 1.0]),
        Length::from_mm(1.0),
        Length::from_mm(12.0 * (1.0 + t * t).sqrt()),
        &Document::default(),
    )
    .unwrap()
    .body;
    boolean(
        &plate,
        &disc,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// PF3316: the small hole tangent to the side at the bottom edge (pivot 0) and leaning into
/// it, or at the top edge (pivot 10) leaning into it the other way: the side's section is an
/// ellipse whose tip lies on the edge, the two crossings of the edge `2 r t` apart
/// (under the coincidence: one vertex), so the slot it cuts up the side meets the face's
/// edge at a point and the solid touches itself there. The ellipse's tip turns with a radius
/// of curvature of a few microns: its two branches leave the vertex along the edge both
/// ways and turn up into the side within the zone. The walk of the side's pieces read the
/// two, pi apart, as one touch ordered by their curvatures (`lens_touch`) and crossed the
/// slot: `Defect(Trace)`. The cut builds the exact body: one solid, its only Full finding
/// the vertex contact at the tip (`VertexNotManifold` of two pieces, the shared-vertex form
/// of a vertex contact, 04 D5/BO7), at the closed-form volume. The edge's dip into the hole
/// (`r t^2 / 2`, `5e-13` to `4.5e-12`: past what the operands cannot tell apart, under the
/// resolution) is gone into the vertex: named and recorded (the 12-12 point-touch ruling, as
/// PF3435's dips), one record bounding the notch. The pin refuses these (`Status(1001)`).
#[test]
fn a_small_hole_leaning_into_a_blocks_side_from_its_edge_builds_the_vertex_touch() {
    for (t, pivot, z, want) in [
        (1e-6, 0.0, 0.0, 208.584_073_702_600),
        (1.5e-6, 0.0, 0.0, 208.584_073_902_244),
        (2e-6, 0.0, 0.0, 208.584_074_138_657),
        (3e-6, 0.0, 0.0, 208.584_074_703_312),
        (-1e-6, 10.0, 10.0, 208.584_073_702_600),
        (-1.5e-6, 10.0, 10.0, 208.584_073_902_244),
        (-2e-6, 10.0, 10.0, 208.584_074_138_657),
        (-3e-6, 10.0, 10.0, 208.584_074_703_312),
    ] {
        let got = small_cut(t, pivot).unwrap_or_else(|e| panic!("t {t:e} pivot {pivot}: {e:?}"));
        // besides the dip, the touch the slot leaves is said, once (PF8581)
        let list = &got.report.warnings;
        let touch = |w: &&scx_brep::op::Warning| matches!(w.kind, WarningKind::Pinched { .. });
        let touches = list.iter().filter(touch).count();
        assert_eq!(
            (touches, crate::x::removed_named(&got)),
            (1, list.len() - 1),
            "t {t:e} pivot {pivot}: {list:?}"
        );
        assert!(
            crate::x::removed_named(&got) > 0,
            "t {t:e} pivot {pivot}: the dip is named"
        );
        assert_eq!(got.body.removed().len(), 1, "t {t:e} pivot {pivot}");
        // the lens on a face of the edge lies within the dip's chord `2 r t` and its depth
        // `r t^2 / 2`: the record's area holds it, and stays within the zone's disc
        let lens = 2.0 * t.abs() * 0.5 * t * t;
        let area = got.body.removed()[0].area;
        assert!(
            area >= lens && area <= std::f64::consts::PI * 1e-10,
            "t {t:e} pivot {pivot}: area {area:e} against {lens:e}"
        );
        let b = &got.body;
        assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "t {t:e}");
        let r =
            scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
        assert!(r.undecided.is_empty(), "t {t:e}: {r:?}");
        let [scx_check::Finding::VertexNotManifold { vertex, pieces: 2 }] = r.list[..] else {
            panic!("t {t:e} pivot {pivot}: {:?}", r.list);
        };
        let at = b.vertex(vertex).unwrap().point();
        assert!(
            at.distance(Point3::new(3.0, 4.0, z)) < 1e-9,
            "t {t:e}: the touch at {at:?}"
        );
        let v = scx_mass::volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - want).abs() <= 1e-11 * want,
            "t {t:e}: volume {v} vs {want}"
        );
    }
}

/// A block `w x h x 10` less a disc of radius `r` about `(cx, h - r)`, tangent to the side
/// `y = h` at height `pivot` and tilted `t` about x there.
fn knife_cut(r: f64, t: f64, pivot: f64) -> Result<Done<NoItems>, BooleanError> {
    let (w, h, cx) = if r > 5.0 {
        (31.0, 29.0, 15.5)
    } else {
        (6.0, 4.0, 3.0)
    };
    let plate = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [w, h, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let disc = cylinder(
        &frame([cx, h - r - t * (pivot + 1.0), -1.0], [0.0, t, 1.0]),
        Length::from_mm(r),
        Length::from_mm(12.0 * (1.0 + t * t).sqrt()),
        &Document::default(),
    )
    .unwrap()
    .body;
    boolean(
        &plate,
        &disc,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// PF3853: the hole tangent to the side at its bottom edge (pivot 0) or top edge (pivot 10),
/// leaning away from it by exactly half the zone over the half height: the side stands 0 to
/// the zone (1e-5) off the hole from the pivot to the far edge. The depth rule reads that as
/// a line contact, the wall between thinner than the resolution everywhere but its far edge;
/// the mouth's lines, placed the zone off at the far end, closed to rounding apart there and
/// ended on the pivot, where no point could end them (`Defect(LooseSection)`,
/// `Defect(Trace)`). The mouth is a slot (the knife edge between the lines, which open a
/// strip below this lean, and no mouth past it): the wall is opened from the pivot to two
/// thirds of the height, between lines standing the zone off at the slot's top and the
/// hole's circle there. One solid, Full clean, every warning naming the opened wall, one
/// record whose bound holds the wall removed (the exact cut's volume less the body's). The
/// pin is not run here (tilt-touch-2's family; it refuses the leaning-into twins,
/// `Status(1001)`).
#[test]
fn a_hole_leaning_half_the_zone_away_from_a_blocks_side_opens_a_slot() {
    for (r, t, pivot) in [
        (1.0, -1e-6, 0.0),
        (1.0, 1e-6, 10.0),
        (10.0, -1e-6, 0.0),
        (10.0, 1e-6, 10.0),
    ] {
        let tag = format!("r {r} t {t:e} pivot {pivot}");
        let got = knife_cut(r, t, pivot).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let b = &got.body;
        assert_eq!(b.regions().filter(|g| g.is_solid()).count(), 1, "{tag}");
        let rep =
            scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
        assert!(rep.is_clean(), "{tag}: {:?}", rep.list);
        assert!(
            crate::x::removed_named(&got) > 0,
            "{tag}: the wall is named"
        );
        assert_eq!(
            crate::x::removed_named(&got),
            got.report.warnings.len(),
            "{tag}: {:?}",
            got.report.warnings
        );
        assert_eq!(b.removed().len(), 1, "{tag}: {:?}", b.removed());
        let block = if r > 5.0 {
            31.0 * 29.0 * 10.0
        } else {
            6.0 * 4.0 * 10.0
        };
        // the hole's horizontal section is an ellipse of area pi r^2 sqrt(1 + t^2)
        let exact = block - std::f64::consts::PI * r * r * (1.0 + t * t).sqrt() * 10.0;
        let v = scx_mass::volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let lost = exact - v;
        assert!(
            lost > 0.0 && lost <= crate::x::removed_bound(&got),
            "{tag}: lost {lost:e} against the record {:?}",
            b.removed()
        );
    }
}
