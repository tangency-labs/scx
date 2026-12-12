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
use scx_brep::{Brep, Document};
use scx_local::blend::stored_supports;
use scx_local::{DeleteUnsupported, LocalCause, LocalError, TANGENT_ANGLE};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block less its hole, extruded from z = 0 to z = 10, every edge rounded by 1.
fn holed_block_rounded() -> Brep {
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
    with_cx(|cx| blend(&b, &[ask], cx))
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
/// hole's cubic wall too. Round 27 (the rim round at the cubic's end) rolls between the cap
/// 9 and the vertical round 11, whose net its blend reads as a NURBS support: its rail to
/// round 11, edge 67, is tangent by that definition (row PF3022), and the drop reads it so.
/// The fitted net itself makes 2.67e-8 to 2.71e-8 rad with round 11 there (at the edge's
/// parameter -0.953125), past the drop's 1e-8, so a proof on the nets refutes it (before
/// PF3022 nothing was dropped and the shell fell back to re-blending face 14, refused as a
/// chain); a tighter enclosure of the net does not move that (row PF2475).
///
/// Past the drop, the ring of rounds round the hole's rim needs the band closure over the
/// hole's walls, two of which are procedural rounds. The band grows each by its own
/// extension and refuses by name where it cannot: round 11's is refused as not exact (row
/// PF2431). This test pins that refusal, and moves to the cavity's check against the pin
/// with that row.
#[test]
fn the_rounded_holed_block_shells_inward_by_2() {
    let b = holed_block_rounded();
    let body = vol(&b);
    assert!((body - 5_425.863_085_173_9).abs() <= 1e-8 * body, "{body}");
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx));
    match made {
        Err(OffsetError::Local(LocalError::Unsupported(LocalCause::Delete(
            DeleteUnsupported::BlendSideUnextended { face, cause },
        )))) => {
            assert_eq!((face.raw(), cause), (11, "extension_not_exact"));
        }
        Ok(_) => {
            panic!("the shell builds (row PF2431): check its cavity, the pin's 1784.6930194884")
        }
        Err(e) => panic!("{e:?}"),
    }
    // round 27 is a round by its stored definition, between the cap 9 and round 11 (on its
    // net): its rail to round 11 is edge 67 (row PF3022)
    let f27 = b.faces().find(|f| f.id().raw() == 27).unwrap().id();
    let supports: Vec<u32> = stored_supports(&b, f27)
        .unwrap()
        .into_iter()
        .map(scx_brep::FaceId::raw)
        .collect();
    assert_eq!(supports, [9, 11]);
    // the nets themselves: past the drop's angle across edge 67, by the net's fit
    let e67 = b.edges().find(|e| e.id().raw() == 67).unwrap().id();
    let mut budget = Budget::new(1_000_000_000);
    let across = tangent_all_along(&b, e67, TANGENT_ANGLE, &mut budget, &Stop::new()).unwrap();
    match across {
        Tangency::NotTangent { angle, .. } => {
            assert!(angle.lo > TANGENT_ANGLE && angle.hi < 3e-8, "{angle:?}");
        }
        t => panic!("{t:?}"),
    }
}
