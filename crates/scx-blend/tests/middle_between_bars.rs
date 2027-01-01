// Written for solidcorex. Apache-2.0.
//! #3573: two bars of radius 15 and height 30, their axes 28 apart, united, and an upright edge
//! between them rounded by 10 with a smooth section of a given middle radius.
//!
//! The volumes are worked out apart from the kernel, from the section's definition: the feet of the
//! ball as series in its radius, their jets joined by `(1-t)^(n+1)` and `t^(n+1)`, the smaller weight
//! whose curvature at the middle (by differences) is the one asked for, and the area between that
//! curve and the two arcs to the corner, times 30.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The two bars, the one at `-14 way` first, and the edge between them at the side of `+y`.
fn bars(way: f64, splines: bool, doc: Document) -> (Brep, EdgeId) {
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let [a, b] = [-14.0, 14.0].map(|x| {
        let at = Point3::new(x * way, 0.0, 0.0);
        let frame = Frame::new(at, Vec3::Z, Vec3::new(0.6, 0.8, 0.0)).unwrap();
        scx_make::cylinder(&frame, mm(15.0), mm(30.0), cx)
            .unwrap()
            .body
    });
    let mut body = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
    if splines {
        body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    }
    let between = |e: &scx_brep::Edge<'_>| {
        let [p, q] = e.ends().map(|v| body.vertex(v).unwrap().point());
        p.x.abs() < 1e-6 && q.x.abs() < 1e-6 && p.y > 1.0 && (p.z - q.z).abs() > 29.0
    };
    let edge = body.edges().find(between).unwrap().id();
    (body, edge)
}

const G2: SmoothOrder = SmoothOrder::G2;
const G3: SmoothOrder = SmoothOrder::G3;

/// One solid with nothing found, whichever bar comes first, as cylinders and as their spline copies.
#[test]
fn a_smooth_round_of_a_middle_radius_adds_its_volume() {
    let doc = Document::default();
    for (way, splines) in [(1.0, false), (-1.0, false), (1.0, true)] {
        let (body, edge) = bars(way, splines, doc);
        let before = vol(&body);
        for (order, middle, added) in [
            (G2, 16.0, 492.069_571),
            (G2, 20.0, 581.111_123),
            (G2, 25.0, 641.171_062),
            (G3, 16.0, 514.541_431),
        ] {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(10.0)),
                section: Section::Smooth {
                    order,
                    fullness: Fullness::MiddleRadius(mm(middle)),
                },
            };
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{way} {splines} {order:?} {middle} {proofs:?}");
                let mut settings = Settings::new();
                settings.proofs = proofs;
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = blend(&body, core::slice::from_ref(&ask), cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let round = &got.done.body;
                let more = vol(round) - before;
                assert!((more - added).abs() < 2e-5, "{what}: {more} for {added}");
                assert_eq!(round.faces().count(), body.faces().count() + 1, "{what}");
                let found = scx_check::check(round, cx, Scope::Full).unwrap();
                assert_eq!(found.class, Class::Solid, "{what}");
                assert!(
                    found.list.is_empty() && !found.ran_short(),
                    "{what}: {found:?}"
                );
            }
        }
    }
}

/// The least middle radius there is 15.3285: under it none is found, and that is what is said.
#[test]
fn a_middle_radius_under_the_least_is_refused_by_name() {
    let doc = Document::default();
    let (body, edge) = bars(1.0, false, doc);
    for middle in [14.0, 15.0, 15.3285] {
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(10.0)),
            section: Section::Smooth {
                order: G2,
                fullness: Fullness::MiddleRadius(mm(middle)),
            },
        };
        let mut plain = PlainCx::new();
        let e = blend(&body, &[ask], &mut plain.cx(&doc)).unwrap_err();
        let e = format!("{e:?}");
        assert!(e.contains("MiddleRadiusUnreachable"), "{middle}: {e}");
    }
}
