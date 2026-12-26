// Written for solidcorex. Apache-2.0.
//! An equal chamfer beside arcs it has outgrown stands on the sides beyond them, each foot its
//! distance along the face from the edge (ruling D59): the arc's length, then straight on (row
//! `PF9405`). The section is the corner of a square of 20 cut by arcs tangent to its sides, the
//! edge where they meet.
//!
//! Two circles of 2 through the edge cross again further round, so the offsets of feet far round
//! them are those of feet near the edge too: a chamfer of 5 was built 0.136 wide, with no
//! warning, where the arcs hold 0.997. The volumes here are closed forms of the section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const H: f64 = 10.0;
const SIDE: f64 = 20.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The corner's section: arcs of `r` about `(r, y)` and `(y, r)`, tangent to the sides at `y`.
struct Corner {
    r: f64,
    y: f64,
    /// The arcs meet at `(t, t)`.
    t: f64,
}

impl Corner {
    fn new(r: f64, y: f64) -> Self {
        // (t - r)^2 + (t - y)^2 = r^2
        let b = r + y;
        let t = 0.5 * (b - (b * b - 2.0 * y * y).sqrt());
        Self { r, y, t }
    }

    /// The angle each arc turns by.
    fn turn(&self) -> f64 {
        fmath::asin((self.y - self.t) / self.r)
    }

    /// What a chamfer of `d` past the arcs takes: the triangle of its legs on the square's sides
    /// less what the arcs have taken of the square's corner, on each side of `x = y` the triangle
    /// `(0, 0) (y, 0) (t, t)` less the arc's segment.
    fn taken(&self, d: f64) -> f64 {
        let turn = self.turn();
        let leg = self.y + d - self.r * turn;
        let segment = 0.5 * self.r * self.r * (turn - fmath::sin(turn));
        H * (0.5 * leg * leg - 2.0 * (0.5 * self.y * self.t - segment))
    }

    /// The upright prism on it and its edge between the arcs.
    fn prism(&self) -> (Brep, EdgeId) {
        let Self { r, y, t } = *self;
        let q = Point2::new;
        let segments = vec![
            Segment::arc(q(r, y), q(0.0, y), q(t, t), Sense::Forward),
            Segment::arc(q(y, r), q(t, t), q(y, 0.0), Sense::Forward),
            Segment::line(q(y, 0.0), q(SIDE, 0.0)),
            Segment::line(q(SIDE, 0.0), q(SIDE, SIDE)),
            Segment::line(q(SIDE, SIDE), q(0.0, SIDE)),
            Segment::line(q(0.0, SIDE), q(0.0, y)),
        ];
        upright(segments, q(t, t))
    }
}

/// The upright prism on `segments` and its edge at `at`.
fn upright(segments: Vec<Segment>, at: Point2) -> (Brep, EdgeId) {
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(H));
    let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 1.0].iter().all(|k| {
                let p = curve.point(interval.min() + k * interval.length());
                fmath::hypot(p.x - at.x, p.y - at.y) < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, edge)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the chamfer of `d` takes off, its body a clean solid.
fn taken(body: &Brep, edge: EdgeId, d: f64, proofs: Proofs) -> Result<f64, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let out = blend(body, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    Ok(vol(body) - vol(&out))
}

#[test]
fn a_chamfer_past_the_arcs_beside_its_edge_stands_on_the_sides_beyond() {
    // 4.5 built before; 4.7 to 5.13 came out as slivers; from the arcs' second crossing, 5.136
    // round, on, it was refused
    for (corner, sizes) in [
        (
            Corner::new(2.0, 1.2),
            &[4.5, 4.7, 5.0, 5.13, 5.5, 6.5, 8.0, 18.0][..],
        ),
        (Corner::new(2.0, 1.8), &[3.0, 4.0, 5.0, 6.0, 9.0][..]),
        (Corner::new(1.0, 0.6), &[1.0, 2.5, 3.0, 5.0][..]),
    ] {
        let (body, edge) = corner.prism();
        for &d in sizes {
            let truth = corner.taken(d);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = taken(&body, edge, d, proofs)
                    .unwrap_or_else(|e| panic!("r {} at {d} {proofs:?}: {e:?}", corner.r));
                assert!(
                    (got - truth).abs() < 1e-5,
                    "r {} at {d} {proofs:?}: {got}, not {truth}",
                    corner.r
                );
            }
        }
    }
}

/// Two arcs of 2 that close on each other, turning by 2.4 each from one edge to the other. Past
/// their middle, 2.4 round, a chamfer's offsets are those of the chamfer as far short of the other
/// edge, the one a solve from this edge finds: it is built at the size asked or refused, never at
/// that one.
#[test]
fn a_chamfer_past_the_middle_of_a_lens_is_never_the_one_short_of_it() {
    let (r, w) = (2.0, 2.4_f64);
    // the edges on the x axis, the arcs' centres above and below their middle
    let (half, rise) = (r * fmath::sin(0.5 * w), r * fmath::cos(0.5 * w));
    let q = Point2::new;
    let (from, to) = (q(-half, 0.0), q(half, 0.0));
    let (body, edge) = upright(
        vec![
            Segment::arc(q(0.0, rise), from, to, Sense::Forward),
            Segment::arc(q(0.0, -rise), to, from, Sense::Forward),
        ],
        from,
    );
    for d in [1.0, 2.0, 2.8, 3.5, 4.2] {
        // each foot `d` round: a chord of `2 r sin(a / 2)` at `a / 2` from the arc's tangent,
        // so the two chords stand `w - a` apart, with a segment outside each
        let a = d / r;
        let chord = 2.0 * r * fmath::sin(0.5 * a);
        let truth = H * (0.5 * chord * chord * fmath::sin(w - a) + r * r * (a - fmath::sin(a)));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = match taken(&body, edge, d, proofs) {
                Ok(got) => got,
                Err(e) => {
                    assert!(d > 0.5 * r * w, "at {d} {proofs:?}: {e:?}");
                    continue;
                }
            };
            assert!(
                (got - truth).abs() < 1e-5,
                "at {d} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}

/// The same two arcs cut short by a flat 0.3 round before they meet: a chamfer that would stand
/// past them has no face there to stand on. It was built as far from the edge as its feet are from
/// the arcs' second crossing.
#[test]
fn a_chamfer_past_arcs_that_end_at_a_crease_is_not_a_sliver() {
    let (r, w) = (2.0, 2.4_f64);
    let (half, rise) = (r * fmath::sin(0.5 * w), r * fmath::cos(0.5 * w));
    let q = Point2::new;
    let from = q(-half, 0.0);
    // 4.5 of arc from the edge: the lower arc's end and its mirror image
    let end = 4.5 / r - 0.5 * w;
    let (x, y) = (r * fmath::sin(end), r * fmath::cos(end) - rise);
    let (body, edge) = upright(
        vec![
            Segment::arc(q(0.0, rise), from, q(x, -y), Sense::Forward),
            Segment::line(q(x, -y), q(x, y)),
            Segment::arc(q(0.0, -rise), q(x, y), from, Sense::Forward),
        ],
        from,
    );
    for d in [4.55, 4.6, 4.7] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = taken(&body, edge, d, proofs);
            assert!(got.is_err(), "at {d} {proofs:?}: {got:?}");
        }
    }
}
