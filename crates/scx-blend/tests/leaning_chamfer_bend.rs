// Written for solidcorex. Apache-2.0.
//! A block tapered by a few degrees, its leaning uprights rounded, the edge round its large end
//! chamfered, and the chamfer's other edge, on the leaning sides, rounded all round (#2990, row
//! `PF12088`).
//!
//! On the block that widens upwards (#4426), the chamfer is on its small end. Round either
//! of its edges, each time starting from the same chamfer.
//!
//! The chamfer keeps its width square to the edge it is on, and so its flat part and its bend
//! round an upright, tangent to each other on both rails, open up a crease between them: by a
//! thousandth of a radian in the middle. The rounds beside the crease meet on a rib that starts
//! where both touch the upright's round and ends on the crease, nowhere further apart than that
//! angle.
//!
//! What the round takes is held to an integral made without a kernel: the ball's centre found
//! from the two surfaces' distances, and the part between ball and surfaces summed over the
//! planes square to its path. solidcore chamfers the block a little differently; its round takes
//! 0.984847 and 0.271514 there at 3 degrees and on the smaller block, and it refuses 2 degrees, and
//! 3 degrees with a chamfer of 1.5.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Span, Taper, extrude};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// A block and what is asked of it: `size` across at its foot, `degrees` of taper, uprights
/// rounded `upright`, the foot's edge chamfered `chamfer`.
struct Block {
    size: [f64; 3],
    degrees: f64,
    upright: f64,
    chamfer: f64,
    /// Turned about its axis and tilted by this many degrees, away from the origin.
    turned: f64,
}

impl Block {
    fn frame(&self) -> Frame {
        let (s, c) = scx_num::fmath::sin_cos(self.turned.to_radians());
        let at = if self.turned == 0.0 {
            Point3::ORIGIN
        } else {
            Point3::new(731.3, -412.7, 288.1)
        };
        Frame::new(at, Vec3::new(0.0, -s, c), Vec3::new(c, s * c, s * s)).unwrap()
    }

    /// The edges of `b` all of whose points stand between `z[0]` and `z[1]` over the foot.
    fn between(&self, b: &Brep, z: [f64; 2]) -> Vec<EdgeId> {
        self.edges(b, |h| h.iter().all(|h| z[0] < *h && *h < z[1]))
    }

    fn edges(&self, b: &Brep, pick: impl Fn([f64; 3]) -> bool) -> Vec<EdgeId> {
        let f = self.frame();
        let height = |p: Point3| (p - f.origin()).dot(f.z().as_vec());
        b.edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => pick(
                    [0.0, 0.5, 1.0]
                        .map(|t| height(curve.point(interval.min() + interval.length() * t))),
                ),
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    }

    /// The block with its foot chamfered.
    fn chamfered(&self, proofs: Proofs) -> Brep {
        let [w, d, h] = self.size;
        let at = |x: f64, y: f64| Point2::new(0.5 * x * w, 0.5 * y * d);
        let v = [at(-1.0, -1.0), at(1.0, -1.0), at(1.0, 1.0), at(-1.0, 1.0)];
        let sides = v.into_iter().zip(v.into_iter().cycle().skip(1));
        let sides = sides.map(|(p, q)| Segment::line(p, q));
        let region =
            Region::new(sides.collect(), vec![], Document::default().resolution()).unwrap();
        let taper = Taper::new(self.degrees.to_radians(), Corner::Extend);
        let span = Span::new(mm(0.0), mm(h));
        let block = with(proofs, |cx| {
            extrude(&region, &self.frame(), span, taper, cx)
        })
        .unwrap()
        .body;
        let uprights = self.edges(&block, |[a, _, b]| (a - b).abs() > 0.5 * h);
        let rounded = blended(&block, &uprights, round(self.upright), proofs);
        let foot = self.between(&rounded, [-1e-6, 1e-6]);
        let size = Size::Chamfer(Chamfer::Equal(mm(self.chamfer)));
        blended(&rounded, &foot, (size, Section::Chord), proofs)
    }

    /// What a round of `r` along the chamfer's edge on the sides takes, the body clean.
    fn round_takes(&self, r: f64, proofs: Proofs) -> f64 {
        let body = self.chamfered(proofs);
        let rail = self.between(&body, [0.4 * self.chamfer, 1.6 * self.chamfer]);
        vol(&body) - rounded_volume(&body, &rail, r, proofs)
    }
}

fn rounded_volume(body: &Brep, rail: &[EdgeId], r: f64, proofs: Proofs) -> f64 {
    let made = blended(body, rail, round(r), proofs);
    let report = with(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert!(
        report.is_clean(),
        "{:?} {:?}",
        report.list,
        report.undecided
    );
    assert_eq!(report.class, Class::Solid);
    vol(&made)
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn blended(b: &Brep, picks: &[EdgeId], how: (Size, Section), proofs: Proofs) -> Brep {
    let asks = [ask(b, picks, how)];
    with(proofs, |cx| blend(b, &asks, cx)).unwrap().done.body
}

/// `picks` with the edges that run on smoothly from them, blended by `size`.
fn ask(b: &Brep, picks: &[EdgeId], (size, section): (Size, Section)) -> BlendAsk {
    let angles = ChainAngles {
        join: 2f64.to_radians(),
        smooth: 0.5f64.to_radians(),
        stop_where_creases_close: true,
    };
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let edges = tangent_edge_chain(b, picks, &[], angles, budget, &stop)
        .unwrap()
        .edges;
    BlendAsk {
        edges,
        size,
        section,
    }
}

const fn block(degrees: f64, chamfer: f64) -> Block {
    Block {
        size: [50.0, 36.0, 10.0],
        degrees,
        upright: 4.0,
        chamfer,
        turned: 0.0,
    }
}

/// Absolute error in mm³ for the independent volumes, in either direction of taper.
const VOLUME_ERROR: f64 = 2e-5;

fn holds(b: &Block, r: f64, proofs: Proofs, takes: f64) {
    let got = b.round_takes(r, proofs);
    assert!((got - takes).abs() < VOLUME_ERROR, "{got} for {takes}");
}

/// #4426. Independent integral for the widening block, in mm and mm³. In horizontal
/// sections the upright cylinders give ellipses about axes moving by (tan 2°, tan 2°)
/// per mm of height. In a vertical plane normal to the foot, join the two points one
/// mm along the foot and wall. The ball centre is half a mm inside that ruled surface
/// and half a mm from the floor or wall. Integrate the removed strips less the ball
/// patch between its two contacts (flux of (x-y,0,0) on each half corner, plus the
/// straight lengths times their section areas). Doubling 24 Gauss points changed the
/// volumes by less than 1e-8. Check the removal separately from the spline chamfer.
fn widening(upright: f64, proofs: Proofs, chamfered: f64, takes: [f64; 2]) {
    widening_as(Brep::clone, upright, proofs, chamfered, takes);
}

/// [`widening`] on the chamfered block as `written` gives it.
fn widening_as(
    written: impl Fn(&Brep) -> Brep,
    upright: f64,
    proofs: Proofs,
    chamfered: f64,
    takes: [f64; 2],
) {
    let b = Block {
        upright,
        ..block(-2.0, 1.0)
    };
    let body = written(&b.chamfered(proofs));
    let before = vol(&body);
    assert!(
        (before - chamfered).abs() < VOLUME_ERROR,
        "{before} for {chamfered}"
    );
    for (heights, expected) in [[0.4, 1.6], [-1e-6, 1e-6]].into_iter().zip(takes) {
        let rail = b.between(&body, heights);
        assert_eq!(rail.len(), 8);
        let after = rounded_volume(&body, &rail, 0.5, proofs);
        let got = before - after;
        let volume = chamfered - expected;
        assert!(
            (after - volume).abs() < VOLUME_ERROR,
            "{proofs:?} R{upright} {heights:?}: {after} for {volume}"
        );
        assert!(
            (got - expected).abs() < VOLUME_ERROR,
            "{proofs:?} R{upright} {heights:?}: removed {got} for {expected}"
        );
    }
}

#[test]
fn widening_block_both_chamfer_edges() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        widening(4.0, proofs, 18083.3072551, [0.82604844, 0.79425480]);
    }
}

#[test]
fn widening_block_both_chamfer_edges_with_tighter_bends() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        widening(2.0, proofs, 18184.4326120, [0.84445739, 0.81266202]);
    }
}

/// The marches run the other way past the same bends on the mirrored block.
#[test]
fn widening_block_mirrored() {
    let mirrored = |b: &Brep| {
        let doc = Document::default();
        let mut draft = b.edit();
        let across = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
        draft.transform(&across, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        widening_as(
            mirrored,
            2.0,
            proofs,
            18184.4326120,
            [0.84445739, 0.81266202],
        );
    }
}

/// The chamfered block with every face a spline. Those of the chamfer hold inner knots written as
/// often as their degree: nothing in the knots says that the surface is smooth there.
#[test]
fn widening_block_as_splines() {
    let splines = |b: &Brep| {
        let b = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let full = b.faces().filter(|f| {
            let Surface::Nurbs(net) = f.surface() else {
                panic!("{:?} is no spline", f.id());
            };
            [ParamAxis::U, ParamAxis::V].into_iter().any(|axis| {
                let (degree, knots) = (net.degree(axis), net.knots(axis));
                let inner = &knots[degree + 1..knots.len() - degree - 1];
                inner.chunk_by(|a, b| a == b).any(|k| k.len() == degree)
            })
        });
        assert_ne!(full.count(), 0);
        b
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        widening_as(
            splines,
            2.0,
            proofs,
            18184.4326120,
            [0.84445739, 0.81266202],
        );
    }
}

#[test]
fn a_chamfers_edge_on_leaning_sides_is_rounded_at_2_degrees() {
    holds(&block(2.0, 1.0), 0.5, Proofs::Sample, 0.951_512_8);
}

#[test]
fn a_chamfers_edge_on_leaning_sides_is_rounded_at_2_degrees_proved() {
    holds(&block(2.0, 1.0), 0.5, Proofs::Prove, 0.951_512_8);
}

#[test]
fn a_chamfers_edge_on_leaning_sides_is_rounded_at_5_degrees() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        holds(&block(5.0, 1.0), 0.5, proofs, 1.054_271_0);
    }
}

#[test]
fn a_chamfers_edge_on_leaning_sides_is_rounded_at_3_degrees() {
    holds(&block(3.0, 1.0), 0.5, Proofs::Sample, 0.984_921_5);
    holds(&block(3.0, 1.5), 0.6, Proofs::Sample, 1.416_151_8);
}

/// So slight a crease that the two rounds' ends stand less than the resolution apart where they
/// meet it, and not their ends along it.
#[test]
fn a_chamfers_edge_on_sides_that_lean_by_half_a_degree_is_rounded() {
    let b = Block {
        upright: 8.0,
        ..block(0.5, 1.0)
    };
    holds(&b, 0.3, Proofs::Sample, 0.311_919_6);
}

#[test]
fn a_chamfers_edge_on_a_turned_blocks_leaning_sides_is_rounded() {
    let b = Block {
        size: [40.0, 28.0, 8.0],
        degrees: 2.0,
        upright: 3.0,
        chamfer: 0.7,
        turned: 35.0,
    };
    holds(&b, 0.3, Proofs::Sample, 0.271_521_6);
}

/// The work charged buys the round again; a smaller grant, down to a sixteenth, and a stop end it as
/// themselves, never as a refusal of the corner. No least grant is held: the checks of a debug build
/// share out what is left.
#[test]
fn a_grant_or_a_stop_ends_the_round_as_itself() {
    let b = Block {
        size: [40.0, 28.0, 8.0],
        degrees: 2.0,
        upright: 3.0,
        chamfer: 0.7,
        turned: 0.0,
    };
    let body = b.chamfered(Proofs::Sample);
    let asks = [ask(&body, &b.between(&body, [0.28, 1.12]), round(0.3))];
    let within = |settings: Settings, stop: &Stop| {
        let doc = Document::default();
        let settings = settings.with_proofs(Proofs::Sample);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let made = blend(&body, &asks, &mut cx);
        (made, scratch.charged())
    };
    let free = Stop::new();
    let (made, work) = within(Settings::new(), &free);
    let (again, _) = within(Settings::new().with_budget(work), &free);
    let [made, again] = [made, again].map(|b| vol(&b.unwrap().done.body));
    assert!((again - made).abs() < 1e-9, "{again} for {made}");
    for part in [1, 4, 8, 12, 14, 15].map(|k| work / 16 * k) {
        let short = within(Settings::new().with_budget(part), &free)
            .0
            .unwrap_err();
        assert_eq!(
            short.kind(),
            ErrorKind::Exhausted,
            "{part} of {work}: {short:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let stopped = within(Settings::new(), &stop).0.unwrap_err();
    assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{stopped:?}");
}
