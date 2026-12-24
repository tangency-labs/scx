// Written for solidcorex. Apache-2.0.
//! Rounds on a post cut across by a cylinder (row PF5460, a user's `cylinder_intersect`): a
//! cylinder of radius 10 and height 20 on +z, cut by a cylinder of radius 10 along +y
//! through `(10, *, 15)`. The two walls meet in one smooth curve from the top cap's corners
//! `(10 - sqrt 75, +-sqrt(100 - (10 - sqrt 75)^2), 20)` down through `(10, 0, 5)`. Made with its
//! seam at +x, the post's seam ruling would end on that curve at `(10, 0, 5)`; the Boolean
//! puts it on the free ruling at 180 degrees instead (`scx-boolean`'s `seam_off`), where a
//! post made with its seam at -x has it anyway. So the two bodies are one, and so are their
//! rounds.
//!
//! - The cut's curve, picked on either half, is one edge, and its round (radius 2, the
//!   user's) is one face: five faces, the volume of the round on the post made with its seam
//!   at -x (to 1e-6 relative), Full clean with nothing undecided under both proof settings.
//! - The top rim, which the moved seam now splits at `(-10, 0, 20)` as any cylinder's seam
//!   splits its rim, is picked as one tangent chain of its two arcs and rounds (radius 1)
//!   as on the post made with its seam at -x, Full clean.
//! - The cut's two edges, the curve and the straight edge across the top, chamfered 1 (row
//!   PF5981, the case lab's `post_cross_cut_seam` at `chamfer_1`): the curve's chamfer is a net
//!   run round both top corners, the top's a plane, and both lie on the cut's cylinder, so
//!   at each corner the top chamfer's rail on it meets the net twice, once at each corner.
//!   The corner takes the meeting nearest it, as the pin does.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, Chamfer, Size, blend};
use scx_bodyq::{ChainAngles, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, EntityKind, UseGeom};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The post cut across, its seam made toward `seam` (+x or -x).
fn cut_post(seam: f64, proofs: Proofs) -> Brep {
    with(proofs, |cx| {
        let post = made::cylinder(
            &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(seam, 0.0, 0.0)).unwrap(),
            mm(10.0),
            mm(20.0),
            cx.doc,
        )
        .unwrap()
        .body;
        let cutter = made::cylinder(
            &Frame::new(Point3::new(10.0, -15.0, 15.0), Vec3::Y, Vec3::X).unwrap(),
            mm(10.0),
            mm(30.0),
            cx.doc,
        )
        .unwrap()
        .body;
        boolean(&post, &cutter, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep, proofs: Proofs, tag: &str) {
    let found = with(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty(),
        "{tag} {proofs:?}: {found:?}"
    );
}

/// The tangent chain of the edge nearest `at`.
fn chain_at(body: &Brep, at: Point3) -> Vec<EdgeId> {
    let found = pick_at(
        body,
        &[at],
        EntityKind::Edge,
        mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let edge = match found
        .first()
        .unwrap()
        .iter()
        .min_by(|a, b| a.distance.total_cmp(&b.distance))
        .map(|n| n.entity)
    {
        Some(Entity::Edge(e)) => e,
        other => panic!("no edge at {at:?}: {other:?}"),
    };
    let mut chain = tangent_edge_chain(
        body,
        &[edge],
        &[],
        ChainAngles::one(2f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    chain.edges.sort_unstable();
    chain.edges.dedup();
    chain.edges
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with(proofs, |cx| blend(body, &[ask], cx)).unwrap()
}

fn chamfer(body: &Brep, edges: Vec<EdgeId>, d: f64, proofs: Proofs) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with(proofs, |cx| blend(body, &[ask], cx)).unwrap()
}

/// A point of the cut's curve on the post's wall at `x` (in `(0, 10)`), on the side `y`
/// takes: `y = +-sqrt(100 - x^2)`, `z = 15 - sqrt(20 x - x^2)` (the lower branch).
fn on_curve(x: f64, side: f64) -> Point3 {
    Point3::new(
        x,
        side * (100.0 - x * x).sqrt(),
        15.0 - (20.0 * x - x * x).sqrt(),
    )
}

#[test]
fn the_cut_picked_on_either_half_rounds_as_one_face() {
    for proofs in PROOFS {
        let clear = cut_post(-1.0, proofs);
        let body = cut_post(1.0, proofs);
        full_clean(&body, proofs, "cut");
        let reference = {
            let edges = chain_at(&clear, on_curve(3.039, -1.0));
            assert_eq!(edges.len(), 1, "{proofs:?}: the seam at -x");
            round(&clear, edges, 2.0, proofs)
        };
        let v0 = vol(&reference.done.body);
        for side in [-1.0, 1.0] {
            // the user's pick, (3.039, -9.527, 7.821), and its mirror
            let edges = chain_at(&body, on_curve(3.039, side));
            assert_eq!(edges.len(), 1, "{proofs:?} side {side}: one edge");
            let done = round(&body, edges, 2.0, proofs);
            let b = &done.done.body;
            assert_eq!(done.made.len(), 1, "{proofs:?} side {side}: one round face");
            assert_eq!(b.faces().count(), 5, "{proofs:?} side {side}");
            let v = vol(b);
            assert!(
                (v - v0).abs() <= 1e-6 * v0,
                "{proofs:?} side {side}: {v} against {v0}"
            );
            full_clean(b, proofs, "round");
        }
    }
}

#[test]
fn the_top_rim_split_by_the_moved_seam_rounds_as_one_chain() {
    for proofs in PROOFS {
        let at = Point3::new(-10.0 * 0.5f64.sqrt(), 10.0 * 0.5f64.sqrt(), 20.0);
        let rounded: Vec<f64> = [-1.0, 1.0]
            .into_iter()
            .map(|seam| {
                let body = cut_post(seam, proofs);
                let edges = chain_at(&body, at);
                assert_eq!(edges.len(), 2, "{proofs:?} seam {seam}: the rim's two arcs");
                let done = round(&body, edges, 1.0, proofs);
                full_clean(&done.done.body, proofs, "rim round");
                vol(&done.done.body)
            })
            .collect();
        assert!(
            (rounded[0] - rounded[1]).abs() <= 1e-6 * rounded[0],
            "{proofs:?}: {rounded:?}"
        );
    }
}

/// The pin's volume of the post's cut edges chamfered 1 with its seam at 180 degrees, off the
/// cut (pin 64e7045992, `scx-lab-pin run post_cross_cut_seam.rhai blend=chamfer r=1
/// seam=180`). With the seam at 0, on the cut's curve, the pin builds 4335.947164 instead, and
/// its volume moves with the seam from there to 75 degrees (docs/12
/// `chamfer-wedge-at-link-middle`); scx's is the same at every seam.
const PIN_CHAMFER_1: f64 = 4_348.686_125_992_961;

/// The truth of the cut edges chamfered 1 (row PF6132; ruling D59 under D70 B): at every
/// station each foot stands 1 along its face's section in the plane square to the edge, the
/// chamfer the line between them; the two chamfers run on past the top corners and the body
/// keeps what neither removes (the mitre). Derived (coord derivation `truth.py`, row PF6132):
/// the body 4379.621811887 less twice the half y >= 0's removal, the top's wedge
/// `int_S2 sqrt(100 - x^2)` = 4.347829238 and the wall's swept sections
/// `int (|P'| A - M . T')` with each section's area `A` and first moment `M` integrated
/// exactly in polar form about the edge's point (its boundaries met in closed form, the feet
/// walked 1 along each face's section, clipped by the top and the top's wedge), adaptive
/// Gauss-Kronrod to 1e-10 at each level.
const TRUTH_CHAMFER_1: f64 = 4_345.196_443;

/// Both kernels' law today (row PF1992's carried bug, docs/12
/// `equal-chamfer-distance-held-at-one-station`): the sizes become fixed offsets 1 at one wedge,
/// so at `y = 0` the feet stand `sqrt 120 - 10` = 0.954451 down the wall and `10 asin(1 / 11)`
/// = 0.910348 round the cut instead of 1 and 1.
const CARRIED_CHAMFER_1: f64 = 4_348.689_497_966;

/// The post's cut edges, the curve and the straight edge across the top, chamfered 1 with the
/// post's seam made toward `seam`: the volume, Full clean, the post's bottom and wall, the cut,
/// the top and the two chamfers.
fn cut_edges_chamfered(seam: f64, proofs: Proofs) -> f64 {
    let x = 10.0 - 75f64.sqrt();
    let body = cut_post(seam, proofs);
    let mut edges = chain_at(&body, on_curve(3.039, -1.0));
    edges.extend(chain_at(&body, Point3::new(x, 0.0, 20.0)));
    assert_eq!(
        edges.len(),
        2,
        "{proofs:?} seam {seam}: the curve and the top line"
    );
    let done = chamfer(&body, edges, 1.0, proofs);
    let b = &done.done.body;
    full_clean(b, proofs, "chamfer");
    // the post's bottom and wall, the cut, the top and the two chamfers (as the lab's point
    // records)
    assert_eq!(b.faces().count(), 6, "{proofs:?} seam {seam}");
    vol(b)
}

/// Today's law (rows PF1992 and PF6132): delete when PF1992 lands (the truth test below then
/// runs).
#[test]
fn the_cut_edges_chamfer_at_both_top_corners() {
    let mut built = Vec::new();
    for proofs in PROOFS {
        // either side of the seam on the curve's middle, and at 60 degrees, away from the
        // mirror plane
        for seam in [-1.0, 1.0, 60.0] {
            built.push((proofs, seam, cut_edges_chamfered(seam, proofs)));
        }
    }
    let v0 = built[0].2;
    // Prove and Sample fit the curve's chamfer apart by 3.2e-5 (4348.689466, 4348.689498)
    assert!(
        (v0 - CARRIED_CHAMFER_1).abs() < 1e-4,
        "{v0}: the fixed offsets' {CARRIED_CHAMFER_1}"
    );
    for &(proofs, seam, v) in &built {
        assert!(
            (v - v0).abs() <= 1e-6 * v0,
            "{proofs:?} seam {seam}: {v} against {v0}"
        );
        // scx measures a chamfer's distances along its faces' sections (ruling D59), the pin
        // as the straight line (docs/12 `chamfer-section-chord-setback`): on the cut's cylinder
        // (radius 10) the top chamfer's foot is 1 of arc round scx and 20 asin(0.05) =
        // 1.000417 round the pin's, its section 1.8e-4 mm2 smaller, 3.56e-3 mm3 over the
        // top's whole 19.82 mm and a little less over the part the corners leave (the wall's
        // chamfer is read on straight sections by both)
        let gap = v - PIN_CHAMFER_1;
        assert!(
            (3.0e-3..=3.56e-3).contains(&gap),
            "{proofs:?} seam {seam}: {v}, {gap} above the pin's"
        );
    }
}

/// Ruling D59 under D70 B (row PF6132): the chamfer holds 1 along each face's section from
/// the edge at every station, the same body at every seam and in both proof settings, Full
/// clean. The tolerance is the derivation's spread with room for fitted nets; it rejects the
/// fixed offsets' 3.49 by far.
#[test]
#[ignore = "PF1992: a chamfer keeps its one-wedge offsets until it is held from the edge"]
fn the_cut_edges_chamfer_holds_its_distance_at_every_station() {
    for proofs in PROOFS {
        for seam in [-1.0, 1.0] {
            let v = cut_edges_chamfered(seam, proofs);
            assert!(
                (v - TRUTH_CHAMFER_1).abs() < 1e-4,
                "{proofs:?} seam {seam}: {v} against the held law's {TRUTH_CHAMFER_1}"
            );
        }
    }
}

/// Row PF7511: the same chamfer under Sample, each corner's vertex placed by the leave's Sample
/// arm (`Owed::LeaveCross`): the vertex's own figure (the zone where it states none) is at least
/// the measured distance from it to the end there of each edge's curve and of each use's image
/// on its face. The corners' vertices recorded about `1e-15` where the chamfer's curves end
/// `1.76e-7` and more from them.
#[test]
fn a_sampled_corner_records_how_far_its_edges_end_from_it() {
    let proofs = Proofs::Sample;
    let body = cut_post(-1.0, proofs);
    let mut edges = chain_at(&body, on_curve(3.039, -1.0));
    edges.extend(chain_at(&body, Point3::new(10.0 - 75f64.sqrt(), 0.0, 20.0)));
    let b = chamfer(&body, edges, 1.0, proofs).done.body;
    let zone = b.resolution().zone().mm();
    let [mut curves, mut images] = [0; 2];
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for (k, v) in [e.start(), e.end()].into_iter().enumerate() {
            let Some(rec) = v.accuracy() else { continue };
            if rec.basis.decided() != Some(Owed::LeaveCross) {
                continue;
            }
            let says = rec.stated().map_or(zone, |a| a.length().mm());
            let end = |i: &Extent1d| if k == 0 { i.min() } else { i.max() };
            let off = (curve.point(end(interval)) - v.point()).length();
            // rounding in points 20 mm from the origin
            assert!(
                off <= says + 1e-12,
                "{:?} ends {off} from {:?}, which states {says}",
                e.id(),
                v.id()
            );
            curves += usize::from(off > 1e-7);
            for u in e.uses() {
                let UseGeom::Pcurve {
                    curve: pc,
                    interval: over,
                } = u.geom()
                else {
                    continue;
                };
                let face = b.face(u.fin().face).unwrap();
                let lift = face.surface().point(pc.point(end(over)));
                let off = (lift - v.point()).length();
                assert!(
                    off <= says + 1e-12,
                    "{:?}'s image on {:?} ends {off} from {:?}, which states {says}",
                    e.id(),
                    face.id(),
                    v.id()
                );
                images += usize::from(off > 1e-7);
            }
        }
    }
    // the case is here: curves and images that end well off a vertex the leave placed
    assert!(curves >= 2 && images >= 2, "{curves} {images}");
}
