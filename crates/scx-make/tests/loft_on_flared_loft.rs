// Written for solidcorex. Apache-2.0.
//! Two lofts of rounded rectangles sharing a section, and a spline-sided bar flush with a
//! block: every operation both ways round, and the imprint of the one on the other.
//!
//! Truth in closed form. Every section is one rounded rectangle scaled about a point, so a
//! loft between two is a frustum, `V = h A (f^2 + f g + g^2) / 3` between the scales `f` and
//! `g` of the area `A`. The bar's cubic side has control points even in `x`, so the area under
//! it is its width times the mean of their heights.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The rectangle `x0..x1` by `-y..y`, its corners rounded to `r`.
#[derive(Clone, Copy)]
struct Rounded {
    x0: f64,
    x1: f64,
    y: f64,
    r: f64,
}

impl Rounded {
    fn area(self) -> f64 {
        (self.x1 - self.x0) * 2.0 * self.y - (4.0 - PI) * self.r * self.r
    }

    /// Scaled by `f` about `about`, at height `z`.
    fn section(self, about: [f64; 2], f: f64, z: f64) -> Section {
        let Self { x0, x1, y, r } = self;
        let [cx, cy] = about;
        let p = |x: f64, y: f64| Point2::new(cx + f * (x - cx), cy + f * (y - cy));
        let corner = |c, s, e| Segment::arc(c, s, e, Sense::Forward);
        Section::new(
            level(z),
            vec![
                Segment::line(p(x0 + r, -y), p(x1 - r, -y)),
                corner(p(x1 - r, r - y), p(x1 - r, -y), p(x1, r - y)),
                Segment::line(p(x1, r - y), p(x1, y - r)),
                corner(p(x1 - r, y - r), p(x1, y - r), p(x1 - r, y)),
                Segment::line(p(x1 - r, y), p(x0 + r, y)),
                corner(p(x0 + r, y - r), p(x0 + r, y), p(x0, y - r)),
                Segment::line(p(x0, y - r), p(x0, r - y)),
                corner(p(x0 + r, r - y), p(x0, r - y), p(x0 + r, -y)),
            ],
        )
    }

    /// The loft from this rectangle at height 0 to it scaled by `f` about `about` at `z`, and
    /// its volume.
    fn flared(self, about: [f64; 2], f: f64, z: f64) -> (Brep, f64) {
        let ends = [self.section(about, 1.0, 0.0), self.section(about, f, z)];
        let made = loft(
            &ends,
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&Document::default()),
        );
        let volume = z.abs() * self.area() * (1.0 + f + f * f) / 3.0;
        (made.unwrap().body, volume)
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `body` passes the full check and has the volume `v`; one with no faces has none.
fn holds(what: &str, body: &Brep, v: f64) {
    if body.faces().count() == 0 {
        assert!(v == 0.0, "{what}: nothing, not {v}");
        return;
    }
    let d = Document::default();
    let report = scx_check::check(body, &mut PlainCx::new().cx(&d), scx_check::Scope::Full);
    let report = report.unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    let got = volume(body);
    assert!((got - v).abs() <= 1e-9 * v, "{what}: {got}, not {v}");
}

/// Every operation on the two bodies, each with its volume, sharing the volume `common`, both
/// ways round.
fn every_operation(name: &str, bodies: [(&Brep, f64); 2], common: f64) {
    let d = Document::default();
    for first in 0..2 {
        let ((a, va), (b, vb)) = (bodies[first], bodies[1 - first]);
        let order = if first == 0 {
            "as given"
        } else {
            "the other way"
        };
        for (op, v) in [
            (BooleanOp::Union, va + vb - common),
            (BooleanOp::Subtract, va - common),
            (BooleanOp::Intersect, common),
        ] {
            let what = format!("{name}, {order}, {op:?}");
            let done = boolean(a, b, op, &mut PlainCx::new().cx(&d));
            holds(
                &what,
                &done.unwrap_or_else(|e| panic!("{what}: {e}")).body,
                v,
            );
        }
        for kind in [Imprint::Edges, Imprint::EdgesAndFaces] {
            let what = format!("{name}, {order}, {kind:?}");
            let done = imprint(a, b, kind, &mut PlainCx::new().cx(&d));
            holds(
                &what,
                &done.unwrap_or_else(|e| panic!("{what}: {e}")).body,
                va,
            );
        }
    }
}

/// A loft under a low flared one: at the shared section the upper corner walls' rulings are as
/// near to the section's straight edges as 23 degrees, where an edge leaving such a corner was
/// refused as not intersected. Scaled about the end wall's middle that wall is flush; about a
/// corner of the outline two walls are; about elsewhere none is.
#[test]
fn a_loft_joins_a_flared_loft_at_their_shared_section() {
    let shared = Rounded {
        x0: 1.0,
        x1: 70.0,
        y: 20.0,
        r: 8.0,
    };
    let end = [70.0, 0.0];
    for (name, above, high, below) in [
        ("0.5 high", end, 0.5, end),
        ("1 high", end, 1.0, end),
        ("3 high", end, 3.0, end),
        ("two walls flush", [70.0, -20.0], 1.0, [70.0, -20.0]),
        ("leaning", end, 0.5, [60.0, 0.0]),
        ("none flush", [30.0, 5.0], 0.5, [40.0, 0.0]),
    ] {
        let (upper, vu) = shared.flared(above, 0.9, high);
        let (lower, vl) = shared.flared(below, 1.05, -12.0);
        every_operation(name, [(&upper, vu), (&lower, vl)], 0.0);
    }
}

/// The same with every wall of the one going on in the other's.
#[test]
fn a_loft_joins_one_whose_walls_it_goes_on_with() {
    let shared = Rounded {
        x0: 0.0,
        x1: 40.0,
        y: 15.0,
        r: 4.0,
    };
    let about = [20.0, 0.0];
    let (upper, vu) = shared.flared(about, 0.9, 10.0);
    let (lower, vl) = shared.flared(about, 1.1, -10.0);
    every_operation("one cone", [(&upper, vu), (&lower, vl)], 0.0);
}

fn extruded(sides: Vec<Segment>, from: f64, to: f64) -> Brep {
    let d = Document::default();
    let region = Region::new(sides, vec![], d.resolution()).unwrap();
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    extrude(&region, &level(0.0), span, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// A bar with a cubic side, half in a block: the bar's flat side is in the plane of the
/// block's, so the cubic's ends run over the block's wall.
#[test]
fn a_spline_sided_bar_flush_with_a_block() {
    let p = Point2::new;
    let block = extruded(
        vec![
            Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
            Segment::line(p(40.0, 0.0), p(40.0, 30.0)),
            Segment::line(p(40.0, 30.0), p(0.0, 30.0)),
            Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
        ],
        0.0,
        10.0,
    );
    let at = |k: f64| 31.0 - 7.0 * k;
    let bar = extruded(
        vec![
            Segment::line(p(at(3.0), 0.0), p(at(0.0), 0.0)),
            Segment::cubic(
                p(at(0.0), 0.0),
                p(at(1.0), 12.0),
                p(at(2.0), 16.0),
                p(at(3.0), 0.0),
            ),
        ],
        5.0,
        15.0,
    );
    let area = 21.0 * (12.0 + 16.0) / 4.0;
    every_operation("bar", [(&block, 12000.0), (&bar, 10.0 * area)], 5.0 * area);
}
