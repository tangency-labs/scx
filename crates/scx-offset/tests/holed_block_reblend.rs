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
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, shell};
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
/// edge of a dropped round must be proved tangent to the face that stays, the fitted blend
/// nets along the hole's cubic wall too. A point's normal on those nets is 1e-8 wide, so the
/// drop's proof does not decide and the shell falls back to re-blending face 14, refused as
/// a chain (row PF2414: a tighter enclosure about a point decides it).
///
/// Past the drop, the ring of rounds round the hole's rim needs the band closure over the
/// hole's walls, two of which are procedural rounds. The band grows each by its own
/// extension and refuses by name where it cannot (row PF2431; on a tighter enclosure, round
/// 11's extension is refused as not exact). This test pins the chain refusal, and moves to
/// that one, then to the cavity's check against the pin, with those rows.
#[test]
fn the_rounded_holed_block_shells_inward_by_2() {
    let b = holed_block_rounded();
    let body = vol(&b);
    assert!((body - 5_425.863_085_173_9).abs() <= 1e-8 * body, "{body}");
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx));
    match made {
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
            face,
            why: BlendWhy::Chain,
        })) => assert_eq!(face.raw(), 14),
        Ok(_) => {
            panic!("the shell builds (row PF2431): check its cavity, the pin's 1784.6930194884")
        }
        Err(e) => panic!("{e:?}"),
    }
}
