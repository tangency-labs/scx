// Written for solidcorex. Apache-2.0.
//! The end of a prism whose uprights are rounded past its inner circle moved out, at every
//! height (row `PF7483`, the pin's #36673): neighbouring rounds meet at about 1 degree with no
//! flat between them, and the end stays the same outline.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_offset::{Join, offset_faces};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A pentagon's corners, 7.7 from the centre.
fn corners() -> Vec<Point2> {
    (0..5)
        .map(|i| 0.3 + 0.4 * PI * f64::from(i))
        .map(|t| Point2::new(7.7 * fmath::cos(t), 7.7 * fmath::sin(t)))
        .collect()
}

/// The area five rounds of 6.3 leave of it: the inner circle is 6.229, so each side is met by
/// two rounds whose centres lie `c` past the axis from their corners. A round is the sector of
/// half angle `b` less the two triangles between its centre and the axis.
fn outline() -> f64 {
    let (r, a) = (6.3_f64, PI / 5.0);
    let c = r / fmath::cos(a) - 7.7;
    let b = a - fmath::asin(c * fmath::sin(a) / r);
    5.0 * (r * r * b - c * r * fmath::sin(b))
}

/// The prism `h` high, its five uprights rounded 6.3 and its top moved out 1.
fn moved(h: f64, nets: bool, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = corners();
    let sides = (0..5)
        .map(|i| Segment::line(at[i], at[(i + 1) % 5]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let mut b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body;
    if nets {
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        b = scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body;
    }
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| (e.start().point().z - e.end().point().z).abs() > 0.5 * h)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 5);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(6.3)),
        section: Section::Circle,
    }];
    let b = blend(&b, &asks, &mut cx).unwrap().done.body;
    let top = b
        .faces()
        .find(|f| {
            f.loops()
                .all(|l| l.uses().all(|u| (u.start().point().z - h).abs() < 1e-6))
        })
        .unwrap()
        .id();
    offset_faces(&b, &[(top, mm(1.0))], Join::Extend, &mut cx)
        .unwrap()
        .body
}

fn is_the_outline(h: f64, nets: bool, proofs: Proofs) {
    let case = format!("{h} high, nets {nets}, {proofs:?}");
    let b = moved(h, nets, proofs);
    assert_eq!(b.faces().count(), 7, "{case}");
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(&b, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid, "{case}: {report:?}");
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let acc = RelAccuracy::new(1e-11).unwrap();
    let got = volume(&b, acc, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value;
    let want = outline() * (h + 1.0);
    assert!((got - want).abs() <= 1e-9 * want, "{case}: {got} {want}");
}

/// The pin's `a_prism_whose_large_rounds_meet_is_offset_at_every_height`: 728.867013 at 5.
#[test]
fn a_prism_whose_large_rounds_meet_is_offset_at_every_height() {
    assert!((6.0 * outline() - 728.867_013).abs() < 1e-6);
    for h in [
        5.0, 10.0, 12.0, 20.0, 25.0, 30.0, 31.0, 35.0, 40.0, 50.0, 80.0,
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            is_the_outline(h, false, proofs);
        }
    }
}

#[test]
fn a_prism_on_nets_whose_large_rounds_meet_is_offset() {
    for h in [5.0, 31.0] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            is_the_outline(h, true, proofs);
        }
    }
}
