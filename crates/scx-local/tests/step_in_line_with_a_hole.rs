// Written for solidcorex. Apache-2.0.
//! A side moved into a hole of an L-shaped plate whose step lies, if it were carried on, along the
//! hole's straight side or against its round one (#3567). The step ends before the hole, so it
//! has no part in where the loops cross.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::replace_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut Scratch::new(),
        &stop,
        &NoTrace,
    ))
}

/// The plan turned by `turn` about the origin, after `y` is taken as `-y` where `mirrored`.
#[derive(Clone, Copy)]
struct Plan {
    turn: f64,
    mirrored: bool,
}

impl Plan {
    fn at(self, x: f64, y: f64) -> (f64, f64) {
        let y = if self.mirrored { -y } else { y };
        let (c, s) = (cos(self.turn), sin(self.turn));
        (x * c - y * s, x * s + y * c)
    }

    fn prism(self, pts: &[(f64, f64)], z: [f64; 2]) -> Brep {
        let mut pts: Vec<_> = pts.iter().map(|p| self.at(p.0, p.1)).collect();
        if self.mirrored {
            pts.reverse();
        }
        let next = pts.iter().cycle().skip(1);
        let segs = pts.iter().zip(next);
        let segs = segs.map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)));
        let res = Document::default().resolution();
        let region = Region::new(segs.collect(), vec![], res).unwrap();
        let span = scx_make::Span::new(mm(z[0]), mm(z[1]));
        with_cx(Proofs::Prove, |cx| {
            scx_make::prism(&[region], &Frame::WORLD, span, cx)
        })
        .unwrap()
        .body
    }

    /// `b` less a hole through it, round `(x, y)`.
    fn drilled(self, b: &Brep, (x, y): (f64, f64), r: f64) -> Brep {
        let (x, y) = self.at(x, y);
        let frame = Frame::new(Point3::new(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
        let rod = with_cx(Proofs::Prove, |cx| {
            scx_make::cylinder(&frame, mm(r), mm(12.0), cx)
        });
        less(b, &rod.unwrap().body)
    }

    /// The side at `x = 0`, and its surface `d` further in.
    fn side(self, b: &Brep, d: f64) -> (FaceId, Surface) {
        let (x, y) = self.at(1.0, 0.0);
        let inward = Vec3::new(x, y, 0.0);
        b.faces()
            .find_map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return None;
                };
                let (fr, z) = (p.frame(), p.frame().z().as_vec());
                let on = (fr.origin() - Point3::ORIGIN).dot(inward).abs() < 1e-9;
                (on && z.dot(inward).abs() > 1.0 - 1e-12).then(|| {
                    let to = Frame::new(fr.origin() + inward * d, z, fr.x().as_vec()).unwrap();
                    (f.id(), Surface::Plane(Plane::new(to)))
                })
            })
            .unwrap()
    }
}

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The part of a disc of radius `r` further than `h` past its centre.
fn cap(r: f64, h: f64) -> f64 {
    r * r * acos(h / r) - h * (r * r - h * h).sqrt()
}

/// The plate is 20 x 20 x 10 less its corner 12 x 10, so its step runs along `y = 10` from
/// `x = 8`. In the other leg a round hole of radius 1.5 about (3.5, 11.5), or a slot from (3, 11)
/// to (4.5, 11) of radius 1: both touch the line `y = 10`, the slot along its side. The side
/// `x = 0` moves in by 2.5 and opens the hole. What is left is the L less the strip and less the
/// hole's part past the side.
#[test]
fn a_step_in_line_with_a_hole_does_not_stop_a_side_from_opening_it() {
    let l = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (8.0, 10.0),
        (8.0, 20.0),
        (0.0, 20.0),
    ];
    let d = 2.5;
    for mirrored in [false, true] {
        for turn in [0.0, 0.6131, PI / 2.0] {
            let plan = Plan { turn, mirrored };
            let plate = plan.prism(&l, [0.0, 10.0]);
            let round = plan.drilled(&plate, (3.5, 11.5), 1.5);
            let middle = [(3.0, 10.0), (4.5, 10.0), (4.5, 12.0), (3.0, 12.0)];
            let slot = less(&plate, &plan.prism(&middle, [-1.0, 11.0]));
            let slot = plan.drilled(&slot, (3.0, 11.0), 1.0);
            let slot = plan.drilled(&slot, (4.5, 11.0), 1.0);
            for (what, b, hole) in [
                ("round", round, cap(1.5, d - 3.5)),
                // the middle, the half disc past it and what is left of the other half
                ("slot", slot, 3.0 + cap(1.0, d - 3.0)),
            ] {
                let with = [plan.side(&b, d)];
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{what}, turned {turn}, mirrored {mirrored}, {proofs:?}");
                    let got = with_cx(proofs, |cx| replace_faces(&b, &with, cx));
                    let body = got.unwrap_or_else(|e| panic!("{case}: {e:?}")).body;
                    let full = with_cx(proofs, |cx| scx_check::check(&body, cx, Scope::Full));
                    let full = full.unwrap();
                    assert_eq!(full.class, Class::Solid, "{case}");
                    assert!(full.list.is_empty(), "{case}: {:?}", full.list);
                    let v = volume(
                        &body,
                        RelAccuracy::new(1e-11).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    let (v, want) = (v.unwrap().value, 10.0 * (280.0 - 20.0 * d - hole));
                    assert!((v - want).abs() < 1e-8 * want, "{case}: {v} for {want}");
                }
            }
        }
    }
}
