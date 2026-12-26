// Written for solidcorex. Apache-2.0.
//! The holed block of row PF2410, every edge rounded by 1, shelled inward by 2 (row PF2414).
//! The block is 30 x 20 x 10, less a hole through it on the profile (10, 7), (20, 7),
//! (20, 10), the cubic from (20, 10) over (18, 14) and (12, 14) to (10, 10), and (10, 10).
//!
//! Truth: the pin (ba1011fe0d) builds the round with a volume of 5425.8630851739 and its
//! shell -2 with a cavity of 1784.6930194884 (the round less the shell). The pin's answer,
//! not a closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{Tangency, tangent_all_along};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_local::TANGENT_ANGLE;
use scx_local::blend::stored_supports;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block less its hole, extruded from z = 0 to z = 10, every edge rounded by 1 under
/// `proofs`.
fn holed_block_rounded(proofs: Proofs) -> Brep {
    holed_block_rounded_under(proofs, false)
}

/// [`holed_block_rounded`] with geometry promotion disabled where `bare` (row PF6194).
fn holed_block_rounded_under(proofs: Proofs, bare: bool) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let line = |a: Point2, b: Point2| Segment::line(a, b);
    let doc = Document::default();
    let outer = vec![
        line(p(0.0, 0.0), p(30.0, 0.0)),
        line(p(30.0, 0.0), p(30.0, 20.0)),
        line(p(30.0, 20.0), p(0.0, 20.0)),
        line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let hole = vec![
        line(p(10.0, 7.0), p(20.0, 7.0)),
        line(p(20.0, 7.0), p(20.0, 10.0)),
        Segment::Cubic {
            start: p(20.0, 10.0),
            c1: p(18.0, 14.0),
            c2: p(12.0, 14.0),
            end: p(10.0, 10.0),
        },
        line(p(10.0, 10.0), p(10.0, 7.0)),
    ];
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = with_cx(|cx| {
        scx_make::extrude(&region, &frame, scx_make::Span::new(mm(0.0), mm(10.0)), cx)
    })
    .unwrap()
    .body;
    let ask = BlendAsk {
        edges: b.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(bare);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(&b, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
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

/// The rounds collapse (the wall 2 passes their radius 1), so the shell drops them: every
/// edge of a dropped round to a face that stays must be tangent, the blend rounds along the
/// hole's cubic wall too. The rim round at the cubic's (10, 10) end rolls between the bottom
/// cap and the vertical round there, whose net its blend reads as a NURBS support: its rail to
/// that round is tangent by that definition (row PF3022), and the drop reads it so.
/// The fitted net itself makes 2.67e-8 to 2.71e-8 rad with that round there (at the edge's
/// parameter -0.953125), past the drop's 1e-8, so a proof on the nets refutes it (before
/// PF3022 nothing was dropped and the shell fell back to re-blending face 14, refused as a
/// chain); a tighter enclosure of the net does not move that (row PF2475).
///
/// Past the drop, the ring of rounds round the hole's rim needs the band closure over the
/// hole's walls, two of which are procedural rounds (11 and 12, the line-to-cubic corners).
/// The band grows each along its spine to the cap (row PF2414; across its section, past its
/// feet, it was refused as not exact, row PF2431, and nothing reads it there) and meets the
/// cap on the round's net, which its points are exactly. The shell then builds, under Prove
/// and Sample alike: 64 faces, as the pin's, and a cavity of 1784.69306889 against the pin's
/// 1784.6930194884 (2.8e-8 apart, relatively; the pin's offset of the rounds is a fitted
/// net), Full clean.
#[test]
fn the_rounded_holed_block_shells_inward_by_2() {
    let b = holed_block_rounded(Proofs::Prove);
    let body = vol(&b);
    assert!((body - 5_425.863_085_173_9).abs() <= 1e-8 * body, "{body}");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = with_proofs(proofs, |cx| shell(&b, &[], mm(-2.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        let cavity = body - vol(&made.body);
        let pin = 1_784.693_019_488_4;
        assert!((cavity - pin).abs() <= 1e-7 * pin, "{proofs:?}: {cavity}");
        assert_eq!(made.body.faces().count(), 64, "{proofs:?}");
        let r = with_cx(|cx| scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap());
        assert!(r.is_clean(), "{proofs:?}: {r:?}");
    }
    // the vertical round's net is its cylinder (row PF8757), so the round between it and the
    // plane is the exact torus, and proved tangent to it all along
    let (torus, across) = rim_round_beside_the_vertical(&b);
    assert!(torus);
    assert!(matches!(across, Tangency::Tangent { .. }), "{across:?}");
}

/// With geometry promotion disabled the vertical round's net is read as no cylinder: the rim
/// round beside it is a round by its stored definition, and the two nets themselves are past
/// the drop's angle across the rail, by their fit (rows PF3022, PF2475).
#[test]
fn a_rim_round_beside_a_rounds_net_is_not_tangent_by_the_nets() {
    let (torus, across) =
        rim_round_beside_the_vertical(&holed_block_rounded_under(Proofs::Prove, true));
    assert!(!torus);
    match across {
        Tangency::NotTangent { angle, .. } => {
            assert!(angle.lo > TANGENT_ANGLE && angle.hi < 3e-8, "{angle:?}");
        }
        t => panic!("{t:?}"),
    }
}

/// The rim round of `b` at the cubic's (10, 10) end, between the bottom cap and the vertical
/// round there: whether it is a torus, and how it meets the vertical round along their rail.
fn rim_round_beside_the_vertical(b: &Brep) -> (bool, Tangency) {
    // the faces' numbers follow the order the extrusion and the blend make them in, so all
    // three are found by geometry
    let bottom = b
        .faces()
        .find(|f| !mids(b, f.id()).is_empty() && mids(b, f.id()).iter().all(|m| m.z.abs() < 1e-9))
        .unwrap()
        .id();
    let verticals: Vec<_> = b
        .faces()
        .filter(|f| {
            stored_supports(b, f.id()).is_some()
                && mids(b, f.id())
                    .iter()
                    .all(|m| (m.x - 10.0).abs() < 0.5 && (m.y - 10.0).abs() < 0.5)
        })
        .collect();
    assert_eq!(verticals.len(), 1);
    let f11 = verticals[0];
    let beside = |f: &scx_brep::Face<'_>, g: scx_brep::FaceId| {
        let g = b.face(g).unwrap();
        f.uses()
            .any(|u| g.uses().any(|v| v.record().edge == u.record().edge))
    };
    let rounds: Vec<_> = b
        .faces()
        .filter(|f| {
            ![bottom, f11.id()].contains(&f.id()) && beside(f, bottom) && beside(f, f11.id())
        })
        .collect();
    assert_eq!(rounds.len(), 1);
    let round = rounds[0];
    // its rail to the vertical round: the edge both use
    let rails: Vec<_> = round
        .uses()
        .map(|u| u.record().edge)
        .filter(|&e| f11.uses().any(|v| v.record().edge == e))
        .collect();
    assert_eq!(rails.len(), 1);
    let rail = rails[0];
    let mut budget = Budget::new(1_000_000_000);
    let across = tangent_all_along(b, rail, TANGENT_ANGLE, &mut budget, &Stop::new()).unwrap();
    (matches!(round.surface(), Surface::Torus(_)), across)
}

/// The same shell of the block rounded by samples. With geometry promotion disabled the rounds
/// beside the vertical ones are nets that claim no bound, so that their rails are tangent, on
/// which the drop rests, is only measured. The shell says so on its result under Prove too.
/// With promotion they are exact tori (row PF8757): the vertical rounds, nets still, stay, and
/// each torus is proved tangent to the one beside it, so the drop rests on nothing measured, as
/// on the certified rounds. The volume is the certified one's (the bar as above).
#[test]
fn a_drop_that_rests_on_sampled_rounds_says_so() {
    let (torus, across) = rim_round_beside_the_vertical(&holed_block_rounded(Proofs::Sample));
    assert!(torus);
    assert!(matches!(across, Tangency::Tangent { .. }), "{across:?}");
    for (rounds, bare, says) in [
        (Proofs::Prove, false, false),
        (Proofs::Sample, false, false),
        (Proofs::Sample, true, true),
    ] {
        let b = holed_block_rounded_under(rounds, bare);
        let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{rounds:?}: {e:?}"));
        let cavity = vol(&b) - vol(&made.body);
        let pin = 1_784.693_019_488_4;
        assert!((cavity - pin).abs() <= 1e-6 * pin, "{rounds:?}: {cavity}");
        let noted = made.body.noted();
        let rests = noted.iter().any(|n| n.owed() == Some(Owed::TraceAtSeam));
        assert_eq!(rests, says, "{rounds:?}, bare {bare}: {noted:?}");
    }
}

/// The block rounded by samples with geometry promotion disabled, then moved aside and turned:
/// its rounds go by their definitions where they stand now (row PF7689), so it shells to the
/// same volume, and owes the same.
#[test]
fn a_block_rounded_by_samples_and_moved_is_shelled_as_it_was() {
    let doc = Document::default();
    let b = holed_block_rounded_under(Proofs::Sample, true);
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let aside = Affine::translation(Vec3::new(30.0, -7.0, 2.0));
    let turned = Affine::rotation(Point3::new(5.0, 0.0, 1.0), axis, 0.7).unwrap();
    for (what, map) in [("aside", aside), ("turned", turned)] {
        let mut d = b.clone().into_draft();
        d.transform(&map, &doc).unwrap();
        let moved = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = with_proofs(proofs, |cx| shell(&moved, &[], mm(-2.0), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e:?}"));
            let cavity = vol(&moved) - vol(&made.body);
            let pin = 1_784.693_019_488_4;
            assert!((cavity - pin).abs() <= 1e-6 * pin, "{what}: {cavity}");
            let noted = made.body.noted();
            let rests = noted.iter().any(|n| n.owed() == Some(Owed::TraceAtSeam));
            assert!(rests, "{what}, {proofs:?}: {noted:?}");
        }
    }
}

/// The midpoints of `face`'s edges.
fn mids(b: &Brep, face: scx_brep::FaceId) -> Vec<Point3> {
    b.face(face)
        .unwrap()
        .uses()
        .filter_map(|u| {
            let EdgeShape::Curve { curve, interval } = b.edge(u.record().edge)?.shape() else {
                return None;
            };
            Some(curve.point(interval.mid()))
        })
        .collect()
}
