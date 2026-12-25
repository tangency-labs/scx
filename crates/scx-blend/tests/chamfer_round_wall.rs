// Written for solidcorex. Apache-2.0.
//! A chamfer between a plate and a round wall standing on it (a ring, a ball, a lying
//! cylinder), wider than the wall lets it be: the pin's #31445 tests (row `PF4822`,
//! `crate::chamfer_section`'s `blocked_by` and the landing test the pin's `face_reaches` makes).
//!
//! The wall's section is a circle of radius `tube` about `(major, height)` in the half-plane
//! through the z axis, turned about z (a ring, or a ball at `major` 0); the plate's top is
//! `z = 0`. Each size up to the wall's top builds, and adds the closed form
//! [`RoundWall::chamfer_adds`]: by Pappus about z, the triangle of the edge and the two feet
//! less the wall's circular segment between the edge and its foot. Past the largest that fits
//! (where the line from the plate's foot touches the wall's circle at its foot there) the pin
//! fails these inside its fillet solver; scx builds them, the sliver of the wall past the line
//! taken off, as it builds the boss of `sc_past_rim` (row `PF4599`). From the top up there is
//! no chamfer on the wall's curve and the straight section's chamfer lands on the wall at
//! another size than the one asked: refused naming the wall (`SizeError::ChamferThroughFace`,
//! the pin's `NoRoom(RailLeavesFace)`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, Size, SizeError, TraceError,
    blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder, sphere, torus};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: Point3, z: Vec3) -> Frame {
    let x = if z.x.abs() < 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(o, z, x).unwrap()
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

/// The plate 70 x 70 x 30 under `z = 0`, its top raised by `top`.
fn plate(top: f64) -> Brep {
    block(
        &frame(Point3::new(-35.0, -35.0, -30.0), Vec3::new(0.0, 0.0, 1.0)),
        [mm(70.0), mm(70.0), mm(30.0 + top)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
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

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The face of edge `e` whose surface `which` holds for.
fn face_of(body: &Brep, e: EdgeId, which: impl Fn(&Surface) -> bool) -> FaceId {
    body.edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| which(body.face(*f).unwrap().surface()))
        .unwrap()
}

fn chamfer(edges: Vec<EdgeId>, size: Chamfer) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Chamfer(size),
        section: Section::Chord,
    }]
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// `b` checks as one solid.
fn solid(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

/// The size cause of a trace's refusal, if it is one.
fn size_cause(err: &InsertError) -> Option<&SizeError> {
    match err {
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::Size { cause, .. },
            ..
        }) => Some(cause),
        _ => None,
    }
}

/// The pin's `RoundWall` (#31445): a circle of radius `tube` about `(major, height)` turned
/// about z, on the plate's top `z = 0`.
#[derive(Clone, Copy, Debug)]
struct RoundWall {
    major: f64,
    tube: f64,
    height: f64,
}

impl RoundWall {
    /// The angle of the edge about the section's centre, from the outward level line.
    fn edge_angle(self) -> f64 {
        fmath::asin(-self.height / self.tube)
    }

    fn edge_x(self) -> f64 {
        self.major + self.tube * fmath::cos(self.edge_angle())
    }

    /// What a chamfer `d` of the edge adds, by Pappus about z: the triangle of the edge and
    /// the two feet, less the wall's circular segment between the edge and the foot on it. The
    /// wall's foot is `d` round its circle from the edge (Brett's ruling D59, row `PF5783`; the
    /// pin's test takes the chord, `2 asin(d / 2 tube)`).
    fn chamfer_adds(self, d: f64) -> f64 {
        let turn = d / self.tube;
        let foot = self.edge_angle() + turn;
        let (x, z) = (
            self.major + self.tube * fmath::cos(foot),
            self.height + self.tube * fmath::sin(foot),
        );
        let triangle = 0.5 * d * z * (2.0 * self.edge_x() + d + x) / 3.0;
        let segment = 0.5 * self.tube * self.tube * (turn - fmath::sin(turn));
        let reach = 4.0 * self.tube * fmath::powi(fmath::sin(0.5 * turn), 3)
            / (3.0 * (turn - fmath::sin(turn)));
        let middle = self.major + reach * fmath::cos(self.edge_angle() + 0.5 * turn);
        2.0 * PI * (triangle - segment * middle)
    }

    /// The wall joined to the plate, its top cut level at `cut` if given, and the edge
    /// between them (each piece of its circle).
    fn on_a_plate(self, cut: Option<f64>) -> (Brep, Vec<EdgeId>) {
        let doc = Document::default();
        let at = frame(Point3::new(0.0, 0.0, self.height), Vec3::new(0.0, 0.0, 1.0));
        let wall = if self.major > 0.0 {
            torus(
                &at,
                mm(self.major),
                mm(self.tube),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body
        } else {
            sphere(&at, mm(self.tube), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let mut b = op(&plate(0.0), &wall, BooleanOp::Union);
        if let Some(z) = cut {
            b = op(&b, &plate(z), BooleanOp::Intersect);
        }
        let rho = self.edge_x();
        let edge = edges(&b, |q| {
            ((q.x * q.x + q.y * q.y).sqrt() - rho).abs() < 1e-9 && q.z.abs() < 1e-9
        });
        assert!(!edge.is_empty(), "{self:?}: no edge at {rho}");
        (b, edge)
    }
}

/// The pin's `a_chamfer_wider_than_the_round_wall_beside_its_edge_is_refused_at_every_size`
/// (#31445): every size up to the largest that fits adds its closed form; the pin refuses every
/// size past it. Each size is measured along its face (ruling D59, row `PF5783`; the pin's test
/// takes the chord on the wall, docs/12 `chamfer-section-chord-setback`, and its figures are
/// 3, 2.0521 and 6.8404, the tops 4.243, 3 and 10). The largest sizes, where the line from the
/// plate's foot touches the circle at its foot (`(F - C) . (F - P) = 0` for the centre `C`,
/// the wall's foot `F` and the plate's `P`), are 3.1961 on the ring whose edge is level with
/// its tube's centre, 2.1094 on the one sunk by half its tube's radius and 7.0313 on the ball;
/// the tops are `3 pi / 2` = 4.7124, `pi` = 3.1416 and `10 pi / 3` = 10.4720 round the wall
/// from the edge. Short of the top the line on the wall's curve runs through the
/// wall: the pin's solver fails there, scx builds the closed form with the wall's sliver past
/// the line taken off (row `PF4599`, beyond the pin). From the top up the straight section's
/// foot lands on the wall: refused naming it, as the pin refuses, and the top as the size that fits.
#[test]
fn a_chamfer_wider_than_the_round_wall_beside_its_edge_is_refused_at_every_size() {
    let ring = |major, tube, height| RoundWall {
        major,
        tube,
        height,
    };
    for (wall, top, fit, too_large) in [
        (
            ring(17.0, 3.0, 0.0),
            1.5 * PI,
            &[1.0, 2.0, 3.19, 3.2, 4.2, 4.3, 4.7][..],
            &[4.75, 5.0, 6.0, 7.0][..],
        ),
        (
            ring(20.0, 3.0, -1.5),
            PI,
            &[1.0, 2.0, 2.109, 2.11, 2.9, 3.0, 3.1][..],
            &[3.15, 4.0, 5.0, 7.0][..],
        ),
        (
            ring(0.0, 10.0, -5.0),
            10.0 * PI / 3.0,
            &[1.0, 3.0, 7.03, 7.04, 9.9, 10.0, 10.4][..],
            &[10.5, 12.0, 15.0, 21.0][..],
        ),
    ] {
        let (b, edge) = wall.on_a_plate(None);
        let before = vol(&b);
        for &d in fit {
            let made = run(&b, &chamfer(edge.clone(), Chamfer::Equal(mm(d))))
                .unwrap_or_else(|e| panic!("{wall:?}, {d}: {e:?}"));
            solid(&made);
            let (added, want) = (vol(&made) - before, wall.chamfer_adds(d));
            assert!(rel(added, want) < 1e-7, "{wall:?}, {d}: {added} vs {want}");
        }
        for &d in too_large {
            let err = run(&b, &chamfer(edge.clone(), Chamfer::Equal(mm(d))))
                .err()
                .unwrap_or_else(|| panic!("{wall:?}, {d}: built"));
            let fits = through_fits(&err).unwrap_or_else(|| panic!("{wall:?}, {d}: {err:?}"));
            assert!((fits - top).abs() < 1e-6, "{wall:?}, {d}: {fits} vs {top}");
        }
    }
}

/// The largest size a refusal names for a chamfer whose line runs through a face.
fn through_fits(e: &InsertError) -> Option<f64> {
    match size_cause(e) {
        Some(SizeError::ChamferThroughFace { fits, .. }) => fits.map(Length::mm),
        _ => None,
    }
}

/// The pin's `a_chamfer_by_sides_or_along_a_lying_cylinder_wider_than_the_wall_is_refused`
/// (#31445): as above for a chamfer by its sides (5 and 5, and 5 at 45 degrees, along either
/// face), and for a wall that slides along the edge instead of turning about an axis: a
/// cylinder of radius 3 lying in the plate, its top `3 pi / 2` = 4.7124 round it from the edge
/// (ruling D59; the chord 4.243), whose chamfers up to there take the triangle of the edge and
/// the feet less the circle's segment, 70 long.
#[test]
fn a_chamfer_by_sides_or_along_a_lying_cylinder_wider_than_the_wall_is_refused() {
    let ring = RoundWall {
        major: 17.0,
        tube: 3.0,
        height: 0.0,
    };
    let (b, edge) = ring.on_a_plate(None);
    let is_plane = |s: &Surface| matches!(s, Surface::Plane(_));
    let plate_face = face_of(&b, edge[0], is_plane);
    let ring_face = face_of(&b, edge[0], |s| !is_plane(s));
    for along in [plate_face, ring_face] {
        for size in [
            Chamfer::Distances {
                first: mm(5.0),
                second: mm(5.0),
                along,
            },
            Chamfer::DistanceAngle {
                distance: mm(5.0),
                angle: 0.25 * PI,
                along,
            },
        ] {
            let made = run(&b, &chamfer(edge.clone(), size));
            assert!(made.is_err(), "{size:?}: built");
        }
    }

    let doc = Document::default();
    let wall = cylinder(
        &frame(Point3::new(0.0, -35.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
        mm(3.0),
        mm(70.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let lying = op(&plate(0.0), &wall, BooleanOp::Union);
    let before = vol(&lying);
    let edge = edges(&lying, |q| (q.x - 3.0).abs() < 1e-9 && q.z.abs() < 1e-9);
    assert_eq!(edge.len(), 1);
    for d in [1.0, 2.0, 3.0, 4.3, 4.7] {
        let made = run(&lying, &chamfer(edge.clone(), Chamfer::Equal(mm(d))))
            .unwrap_or_else(|e| panic!("cylinder, {d}: {e:?}"));
        solid(&made);
        // the cylinder's foot `d` round it (ruling D59; the pin's chord turns `2 asin(d / 6)`)
        let turn = d / 3.0;
        let want = 70.0 * (0.5 * d * 3.0 * fmath::sin(turn) - 4.5 * (turn - fmath::sin(turn)));
        let added = vol(&made) - before;
        assert!(rel(added, want) < 1e-7, "cylinder, {d}: {added} vs {want}");
    }
    for d in [4.75, 5.0, 7.0] {
        let err = run(&lying, &chamfer(edge.clone(), Chamfer::Equal(mm(d))))
            .err()
            .unwrap_or_else(|| panic!("cylinder, {d}: built"));
        let fits = through_fits(&err).unwrap_or_else(|| panic!("cylinder, {d}: {err:?}"));
        assert!((fits - 1.5 * PI).abs() < 1e-6, "cylinder, {d}: {fits}");
    }
}

/// The pin's `a_chamfer_wider_than_a_cut_ring_beside_its_edge_is_refused` (#31445): the ring
/// cut off level at z = 2, its tube's face `3 asin(2 / 3)` = 2.189 round from the edge. Every
/// size whose foot round the tube (ruling D59, row `PF5783`) lies past the cut has no chamfer
/// on the face and is refused. Where the foot is past the tube's top too (5 is `5 / 3` rad
/// round, past `pi / 2`), the line asked runs through the tube and the straight section's
/// chamfer lands on the tube (1.875 up for 5), not at the size asked: refused naming it, as
/// the pin refuses it. The pin's test names it at 4.5 too, whose chord foot is past the top;
/// its arc foot, 1.5 rad round, is short of it, and 4.5 is refused as 3.5 is. One that clears
/// the cut ring builds its closed form.
#[test]
fn a_chamfer_wider_than_a_cut_ring_beside_its_edge_is_refused() {
    let ring = RoundWall {
        major: 17.0,
        tube: 3.0,
        height: 0.0,
    };
    let (b, edge) = ring.on_a_plate(Some(2.0));
    let before = vol(&b);
    for d in [1.5, 3.5, 4.5, 5.0, 6.5] {
        let made = run(&b, &chamfer(edge.clone(), Chamfer::Equal(mm(d))));
        if d < 2.0 {
            let made = made.unwrap();
            solid(&made);
            let (added, want) = (vol(&made) - before, ring.chamfer_adds(d));
            assert!(rel(added, want) < 1e-7, "{d}: {added} vs {want}");
        } else {
            let err = made.err().unwrap_or_else(|| panic!("{d}: built"));
            if [5.0].contains(&d) {
                // the tube's face ends at the cut
                let fits = through_fits(&err).unwrap_or_else(|| panic!("{d}: {err:?}"));
                let end = 3.0 * fmath::asin(2.0 / 3.0);
                assert!((fits - end).abs() < 1e-4, "{d}: {fits} vs {end}");
            }
        }
    }
}
