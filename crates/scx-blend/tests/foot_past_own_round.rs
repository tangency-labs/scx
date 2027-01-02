// Written for solidcorex. Apache-2.0.
//! The foot of a wall blended after the floor's side was chamfered exactly up to the wall's upright
//! round (row `PF14202`).
//!
//! A step: a floor `z = 0` with a wall on its back half, and the wall's upright edge rounded `r`. The
//! round touches the wall's front `t` from the corner. Chamfering the floor's side by the distance of
//! that line takes the floor off up to it, so the foot's edge ends where the chamfer, the round and the
//! wall meet. The foot's blend ends there on the plane of the floor's edge and the round's line.
//!
//! **Truth.** What the foot's blend adds is the prism over its section up to that plane: the section's
//! area by the edge's length, and where the plane leans, its slope by the section's moment about the wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, BlendOptions, Chamfer, EndStyle, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Corner, Taper};

const BOTH_MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

/// The step: where it stands, the angle between its front and its side in degrees, and its
/// upright round.
#[derive(Clone, Copy, Debug)]
struct Step {
    frame: Frame,
    angle: f64,
    r: f64,
}

impl Step {
    fn new(angle: f64, r: f64) -> Self {
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x).unwrap();
        Self { frame, angle, r }
    }

    /// The same step turned and far from the origin.
    fn moved(self) -> Self {
        let (up, x) = (Vec3::new(0.48, 0.6, 0.64), Vec3::new(0.8, 0.0, -0.6));
        let frame = Frame::new(Point3::new(5000.0, 2000.0, 350.0), up, x).unwrap();
        Self { frame, ..self }
    }

    fn cot(&self) -> f64 {
        1.0 / fmath::tan(self.angle.to_radians())
    }

    /// How far from the corner the round's line lies on the front.
    fn touch(&self) -> f64 {
        self.r / fmath::tan(0.5 * self.angle.to_radians())
    }

    /// The side's chamfer that takes the floor off up to that line.
    fn up_to_it(&self) -> f64 {
        self.touch() * fmath::sin(self.angle.to_radians())
    }

    fn at(&self, [x, y, z]: [f64; 3]) -> Point3 {
        let f = &self.frame;
        f.origin() + f.x() * x + f.y() * y + f.z() * z
    }

    fn prism(&self, pts: &[[f64; 2]], z: [f64; 2]) -> Brep {
        let p = |k: usize| pts.iter().cycle().nth(k).map(|p| Point2::new(p[0], p[1]));
        let segs = (0..pts.len())
            .map(|k| Segment::line(p(k).unwrap(), p(k + 1).unwrap()))
            .collect();
        let doc = Document::default();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
        scx_make::extrude(&region, &self.frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The step with its upright rounded and its side chamfered `side`.
    fn body(&self, side: f64) -> Brep {
        let c = 20.0 * self.cot();
        let floor = [[-50.0, -20.0], [c, -20.0], [-c, 20.0], [-50.0, 20.0]];
        let wall = [[-50.0, 0.0], [0.0, 0.0], [-c, 20.0], [-50.0, 20.0]];
        let b = join(
            &self.prism(&floor, [-10.0, 0.0]),
            &self.prism(&wall, [0.0, 10.0]),
            BooleanOp::Union,
        );
        let upright = self.at([0.0, 0.0, 5.0]);
        let b = run(
            &b,
            upright,
            self.r,
            Kind::Round,
            EndStyle::AsBefore,
            Proofs::Prove,
        );
        let edge = self.at([0.5 * c, -10.0, 0.0]);
        run(
            &b,
            edge,
            side,
            Kind::Chamfer,
            EndStyle::AsBefore,
            Proofs::Prove,
        )
    }

    fn foot(&self) -> Point3 {
        self.at([-25.0, 0.0, 0.0])
    }

    /// What the foot's blend of `f` adds.
    fn added(&self, kind: Kind, f: f64) -> f64 {
        let (area, moment) = match kind {
            Kind::Chamfer => (0.5, 1.0 / 6.0),
            Kind::Round => (1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0),
        };
        area * f * f * (50.0 - self.touch()) + self.cot() * moment * f * f * f
    }
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 480.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = (b.edges().map(|e| (near(&e), e.id())))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.2, "no edge at {p:?}: {d}");
    e
}

fn run(b: &Brep, at: Point3, size: f64, kind: Kind, ends: EndStyle, proofs: Proofs) -> Brep {
    asked(b, at, size, kind, ends, proofs)
        .unwrap_or_else(|e| panic!("{kind:?} {size} {ends:?} {proofs:?}: {e}"))
}

fn asked(
    b: &Brep,
    at: Point3,
    size: f64,
    kind: Kind,
    ends: EndStyle,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
        size: match kind {
            Kind::Round => Size::Radius(Length::from_mm(size)),
            Kind::Chamfer => Size::Chamfer(Chamfer::Equal(Length::from_mm(size))),
        },
        section: match kind {
            Kind::Round => Section::Circle,
            Kind::Chamfer => Section::Chord,
        },
    };
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let (doc, stop) = (Document::default(), Stop::new());
    let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|made| made.done.body)
}

fn vol(b: &Brep) -> f64 {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let to = RelAccuracy::new(1e-12).unwrap();
    volume(b, to, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// `out` is a clean solid of the volume `truth` with `faces` faces.
fn is(case: &str, out: &Brep, truth: f64, faces: usize) {
    let v = vol(out);
    assert!((v - truth).abs() < 2e-6, "{case}: {v}, not {truth}");
    assert_eq!(out.faces().count(), faces, "{case}");
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(out, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{case}");
    scx_check::contract(out, &mut plain.cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
}

/// The issue's table: 20 wide instead of 50, so 30 lengths of the section and of the bodies less.
#[test]
fn the_foot_keeps_its_corner_beside_an_equal_round() {
    let step = Step::new(90.0, 2.0);
    let b = step.body(2.0);
    // 30 more of the two boxes, 20 x 10 and 40 x 10
    let wider = 30.0 * 600.0;
    for (f, want) in [
        (2.0, 11_986.082_593),
        (1.9, 11_982.572_593),
        (1.0, 11_959.082_593),
    ] {
        for proofs in BOTH_MODES {
            let out = run(
                &b,
                step.foot(),
                f,
                Kind::Chamfer,
                EndStyle::AsBefore,
                proofs,
            );
            let truth = vol(&b) + step.added(Kind::Chamfer, f);
            assert!((truth - wider - 0.5 * f * f * 30.0 - want).abs() < 1e-6);
            is(&format!("{f} {proofs:?}"), &out, truth, 12);
        }
    }
}

#[test]
fn every_angle_size_and_style_ends_on_both_side_edges() {
    for angle in [60.0, 75.0, 90.0, 120.0] {
        for r in [1.0, 3.0] {
            for step in [Step::new(angle, r), Step::new(angle, r).moved()] {
                let b = step.body(step.up_to_it());
                for kind in [Kind::Chamfer, Kind::Round] {
                    for f in [0.5, r, 4.0] {
                        for ends in [EndStyle::AsBefore, EndStyle::Square] {
                            let case = format!("{step:?} {kind:?} {f} {ends:?}");
                            let out = run(&b, step.foot(), f, kind, ends, Proofs::Prove);
                            is(&case, &out, vol(&b) + step.added(kind, f), 12);
                        }
                    }
                }
            }
        }
    }
}

/// The mould of the step: the foot is an outer edge there, and the blend takes what it filled.
#[test]
fn the_mould_of_the_step_ends_the_same() {
    for angle in [60.0, 90.0, 120.0] {
        let step = Step::new(angle, 2.0);
        let big = [[-45.0, -15.0], [35.0, -15.0], [35.0, 15.0], [-45.0, 15.0]];
        let b = step.body(step.up_to_it());
        let b = join(&step.prism(&big, [-15.0, 7.0]), &b, BooleanOp::Subtract);
        for kind in [Kind::Chamfer, Kind::Round] {
            for f in [1.0, 2.0] {
                let area = match kind {
                    Kind::Chamfer => 0.5,
                    Kind::Round => 1.0 - PI / 4.0,
                };
                let out = run(&b, step.foot(), f, kind, EndStyle::AsBefore, Proofs::Prove);
                // the block starts 5 further in
                let truth = vol(&b) - step.added(kind, f) + 5.0 * area * f * f;
                is(
                    &format!("{angle} {kind:?} {f}"),
                    &out,
                    truth,
                    b.faces().count() + 2,
                );
            }
        }
    }
}

#[test]
fn a_spline_copy_of_the_round_ends_it_the_same() {
    for angle in [60.0, 90.0] {
        let step = Step::new(angle, 2.0);
        let b = step.body(step.up_to_it());
        let round = (b.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let b = crate::plan::as_nurbs(&b, round);
        for kind in [Kind::Chamfer, Kind::Round] {
            for proofs in BOTH_MODES {
                let out = run(&b, step.foot(), 2.0, kind, EndStyle::AsBefore, proofs);
                let case = format!("{angle} {kind:?} {proofs:?}");
                is(&case, &out, vol(&b) + step.added(kind, 2.0), 12);
            }
        }
    }
}

/// The step with a wall drawn with a draft in degrees, its floor's side chamfered so that `side` of the
/// front is taken. The wall's corner is an arc of 3 that starts on the front 2 from the corner and leaves it
/// at `phi` degrees. With it, the angle in which the foot stands.
fn drafted(step: &Step, phi: f64, draft: f64, side: f64) -> (Brep, f64) {
    let (t, r, p) = (step.r, 3.0_f64, Point2::new);
    let phi = phi.to_radians();
    let (cx, cy) = (-t - r * fmath::sin(phi), r * fmath::cos(phi));
    // where the arc meets the side, the line `x = -y cot`
    let cot = step.cot();
    let (a, b) = (1.0 + cot * cot, cy - cot * cx);
    let y = (b - (b * b - a * (cx * cx + cy * cy - r * r)).sqrt()) / a;
    let (end, out) = (p(-cot * y, y), 20.0 * cot);
    let wall = vec![
        Segment::arc(p(cx, cy), p(-t, 0.0), end, Sense::Forward),
        Segment::line(end, p(-out, 20.0)),
        Segment::line(p(-out, 20.0), p(-60.0, 20.0)),
        Segment::line(p(-60.0, 20.0), p(-60.0, 0.0)),
        Segment::line(p(-60.0, 0.0), p(-t, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(wall, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let taper = Taper::new(-draft.to_radians(), Corner::Extend);
    let mut plain = PlainCx::new();
    let wall = scx_taper::extrude(&region, &step.frame, span, taper, &mut plain.cx(&doc))
        .unwrap()
        .body;
    // a wall that narrows upward leans away from the floor in front of it
    let upright = scx_make::extrude(&region, &step.frame, span, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let away = if vol(&wall) < vol(&upright) {
        1.0
    } else {
        -1.0
    };
    let wedge = PI / 2.0 + away * draft.to_radians().abs();
    let floor = [[-60.0, -20.0], [out, -20.0], [-out, 20.0], [-60.0, 20.0]];
    let b = join(&step.prism(&floor, [-10.0, 0.0]), &wall, BooleanOp::Union);
    // the far end cut square, as the prism of the truth is
    let far = [[-80.0, -30.0], [-50.0, -30.0], [-50.0, 30.0], [-80.0, 30.0]];
    let b = join(&b, &step.prism(&far, [-20.0, 20.0]), BooleanOp::Subtract);
    let at = step.at([0.5 * out, -10.0, 0.0]);
    let side = side * fmath::sin(step.angle.to_radians());
    let (kind, ends) = (Kind::Chamfer, EndStyle::AsBefore);
    (run(&b, at, side, kind, ends, Proofs::Prove), wedge)
}

/// The area a blend of `f` adds in an inside corner of the angle `wedge`.
fn section(kind: Kind, f: f64, wedge: f64) -> f64 {
    match kind {
        Kind::Chamfer => 0.5 * f * f * fmath::sin(wedge),
        Kind::Round => f * f * (1.0 / fmath::tan(0.5 * wedge) - 0.5 * (PI - wedge)),
    }
}

/// A wall drawn with a draft: its upright round is a cone, and the floor and the wall meet at 90 degrees and
/// the draft. The foot ends the same where the side chamfer comes up to the round and where it leaves a
/// strip of floor beside it.
#[test]
fn a_drafted_wall_s_foot_ends_the_same() {
    let step = Step::new(90.0, 2.0);
    for (draft, side) in [-5.0, -0.5, 0.5, 5.0]
        .into_iter()
        .flat_map(|draft| [1.0, 2.0].map(|side| (draft, side)))
    {
        let (b, wedge) = drafted(&step, 0.0, draft, side);
        for (kind, proofs) in [Kind::Chamfer, Kind::Round]
            .into_iter()
            .flat_map(|kind| BOTH_MODES.map(|proofs| (kind, proofs)))
        {
            for f in [1.0, 2.0] {
                let case = format!("{draft} {side} {kind:?} {f} {proofs:?}");
                let got = run(&b, step.foot(), f, kind, EndStyle::AsBefore, proofs);
                let truth = vol(&b) + section(kind, f, wedge) * (50.0 - step.r);
                is(&case, &got, truth, b.faces().count() + 2);
            }
        }
    }
}

/// Where the corner's arc leaves the front at an angle, however small, the edge between a drafted wall's
/// front and its round is a curve, and no plane holds it. The foot is refused by name there, in place of a
/// body short of its corner.
#[test]
fn a_drafted_wall_s_foot_beside_a_curved_upright_is_refused() {
    let step = Step::new(90.0, 2.0);
    for (phi, draft) in [0.01, 0.1, 0.5, 1.0, 2.0, 5.0]
        .into_iter()
        .flat_map(|phi| [3.0, -3.0].map(|draft| (phi, draft)))
    {
        let (b, _) = drafted(&step, phi, draft, 2.0);
        for (kind, proofs) in [Kind::Chamfer, Kind::Round]
            .into_iter()
            .flat_map(|kind| BOTH_MODES.map(|proofs| (kind, proofs)))
        {
            let got = asked(&b, step.foot(), 1.0, kind, EndStyle::AsBefore, proofs);
            assert!(
                matches!(got, Err(InsertError::EndFaces { .. })),
                "{phi} {draft} {kind:?} {proofs:?}: {got:?}"
            );
        }
    }
}

/// The first moment of [`section`] about the foot, along the floor in the wall's own direction: a third of the
/// way for the triangle, and for a round the triangle up to its touching lines less the segment past its arc.
fn moment(kind: Kind, f: f64, wedge: f64) -> f64 {
    let triangle = |g: f64| g * g * g * fmath::sin(wedge) / 6.0;
    let Kind::Round = kind else {
        return triangle(f);
    };
    let (half, arc) = (0.5 * wedge, PI - wedge);
    let chord = fmath::sin(0.5 * arc);
    let segment = 0.5 * f * f * (arc - fmath::sin(arc));
    let centre = 4.0 * f * chord * chord * chord / (3.0 * (arc - fmath::sin(arc)));
    let along = f / fmath::sin(half) - centre;
    triangle(f / fmath::tan(half)) - segment * along / (2.0 * fmath::cos(half))
}

/// A drafted wall whose front and side meet at another angle than a right one: the end leans with the floor's
/// edge, so the foot's blend is longer or shorter the farther out on the floor.
#[test]
fn a_drafted_wall_at_another_angle_ends_on_both_side_edges() {
    for (angle, draft) in [(55.0, 3.0), (105.0, -3.0)] {
        let step = Step::new(angle, 2.0);
        let (b, wedge) = drafted(&step, 0.0, draft, 2.0);
        for (kind, proofs) in [Kind::Chamfer, Kind::Round]
            .into_iter()
            .flat_map(|kind| BOTH_MODES.map(|proofs| (kind, proofs)))
        {
            let got = run(&b, step.foot(), 1.0, kind, EndStyle::AsBefore, proofs);
            let truth =
                vol(&b) + section(kind, 1.0, wedge) * 48.0 + step.cot() * moment(kind, 1.0, wedge);
            let case = format!("{angle} {draft} {kind:?} {proofs:?}");
            is(&case, &got, truth, b.faces().count() + 2);
        }
    }
}
