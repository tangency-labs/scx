// Written for solidcorex. Apache-2.0.
//! A chamfer of an edge in pieces that ends on a curved end face (#3241).
//!
//! The plate is 30 high. Its lower outline runs from `(0, 0)` to `x = 5` in one or more pieces, and an
//! arc of 6.5 about `(-2.5, 6)` closes it the long way round from `(0, 12)`. The arc's cylinder is
//! carried on over the chamfer, away from the edge's end: it is past `x = 0.5` at `y = 0.21`, past
//! `x = 2` at `y = 1.31`, and reaches `x = 4` at `y = 6`. So it passes the joints of the pieces, and
//! ended the first piece alone.
//!
//! What a chamfer takes is found here from the outline: along the line at `t` from each piece, the
//! length between its mitres, or to the far side, that is not in the arc's disc, times `d - t`,
//! over `t`. The disc counts for a piece only where it comes to it over the mitre.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, SurfaceExtension, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, block, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const R: f64 = 6.5;
const LONG: f64 = 5.0;
const HIGH: f64 = 30.0;
pub(crate) const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

pub(crate) fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The lower outline: `(0, 0)`, a joint at each `x` of `joints`, and the far side, the last piece
/// climbing by `slope`.
pub(crate) fn outline(joints: &[f64], slope: f64) -> Vec<Point2> {
    let mut out = vec![Point2::new(0.0, 0.0)];
    out.extend(joints.iter().map(|&x| Point2::new(x, 0.0)));
    let last = joints.last().copied().unwrap_or(0.0);
    out.push(Point2::new(LONG, slope * (LONG - last)));
    out
}

/// What a chamfer of `d` by `down` takes along `line` (module docs).
pub(crate) fn taken(line: &[Point2], d: f64, down: f64) -> f64 {
    taken_under(line, d, |t| (d - t) * down / d)
}

/// What a blend takes along `line` that ends at `d` on the bottom and is `depth(t)` deep at `t`.
pub(crate) fn taken_under(line: &[Point2], d: f64, depth: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 40_000;
    let ways: Vec<Vec2> = line
        .windows(2)
        .map(|w| {
            let v = w[1] - w[0];
            v * (1.0 / v.length())
        })
        .collect();
    // how far a mitre leans along each of its two pieces, for each unit from them
    let lean: Vec<f64> = ways
        .windows(2)
        .map(|w| (w[0].x * w[1].y - w[0].y * w[1].x) / (1.0 + w[0].x * w[1].x + w[0].y * w[1].y))
        .collect();
    let step = d / f64::from(N);
    // the part in the arc's disc of the line along piece `k` at `t` from it, and its start and end
    let along = |k: usize, t: f64| {
        let u = ways[k];
        let o = line[k] + Vec2::new(-u.y, u.x) * t;
        let c = o - Point2::new(-2.5, 6.0);
        let b = c.x * u.x + c.y * u.y;
        let half = (b * b - (c.x * c.x + c.y * c.y - R * R)).max(0.0).sqrt();
        let far = (LONG - o.x) / u.x;
        let from = if k > 0 { t * lean[k - 1] } else { -half - b };
        let to = lean
            .get(k)
            .map_or(far, |l| far.min((line[k + 1] - line[k]).length() - t * l));
        ([-half - b, half - b], [from, to])
    };
    let at = |i: u32| (f64::from(i) + 0.5) * step;
    let mut sum = 0.0;
    let mut reached = true;
    for k in 0..ways.len() {
        // the arc is carried on from piece to piece, over the mitre between them
        reached &= k == 0
            || (0..N).any(|i| {
                let ([enters, leaves], [from, _]) = along(k, at(i));
                enters < from && from < leaves
            });
        for i in 0..N {
            let ([enters, leaves], [from, to]) = along(k, at(i));
            let boss = if reached {
                (leaves.min(to) - enters.max(from)).max(0.0)
            } else {
                0.0
            };
            sum += ((to - from).max(0.0) - boss) * depth(at(i));
        }
    }
    sum * step
}

pub(crate) struct Plate {
    pub(crate) body: Brep,
    pub(crate) line: Vec<Point2>,
    pub(crate) edges: Vec<EdgeId>,
}

impl Plate {
    /// The plate over `line`, turned about `z` by `degrees`, which moves the seam of the arc's
    /// cylinder along the arc, and mirrored in `x` first if `mirror`.
    pub(crate) fn new(line: Vec<Point2>, degrees: f64, mirror: bool) -> Self {
        Self::placed(line, degrees, mirror, Vec2::new(0.0, 0.0))
    }

    /// The plate of [`Self::new`], moved by `out` once it is turned.
    pub(crate) fn placed(line: Vec<Point2>, degrees: f64, mirror: bool, out: Vec2) -> Self {
        let (s, c) = (
            fmath::sin(degrees.to_radians()),
            fmath::cos(degrees.to_radians()),
        );
        let q = |p: Point2| {
            let x = if mirror { -p.x } else { p.x };
            Point2::new(x * c - p.y * s, x * s + p.y * c) + out
        };
        let mut around: Vec<Point2> = line.iter().map(|&p| q(p)).collect();
        around.push(q(Point2::new(LONG, 12.0)));
        around.push(q(Point2::new(0.0, 12.0)));
        let centre = q(Point2::new(-2.5, 6.0));
        let (first, last) = (around[0], around[around.len() - 1]);
        let segments: Vec<Segment> = if mirror {
            around.reverse();
            let arc = Segment::arc(centre, first, last, Sense::Forward);
            around
                .windows(2)
                .map(|w| Segment::line(w[0], w[1]))
                .chain([arc])
                .collect()
        } else {
            let arc = Segment::arc(centre, last, first, Sense::Forward);
            around
                .windows(2)
                .map(|w| Segment::line(w[0], w[1]))
                .chain([arc])
                .collect()
        };
        let doc = Document::default();
        let region = Region::new(segments, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(HIGH));
        let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let edges = line
            .windows(2)
            .map(|w| low_edge(&body, q(w[0] + (w[1] - w[0]) * 0.5), 1e-6))
            .collect();
        Self { body, line, edges }
    }

    fn split(joints: &[f64]) -> Self {
        Self::new(outline(joints, 0.0), 0.0, false)
    }

    /// The face of the bottom.
    pub(crate) fn bottom(&self) -> FaceId {
        let edge = self.body.edge(self.edges[0]).unwrap();
        edge.fins()
            .find_map(|f| {
                let (_, n) = self.body.face(f.face)?.outward_flat()?;
                (n.z.abs() > 0.5).then_some(f.face)
            })
            .unwrap()
    }

    #[track_caller]
    pub(crate) fn holds(&self, chamfer: Chamfer, truth: f64, proofs: Proofs) {
        let got = chamfered(&self.body, &self.edges, chamfer, proofs)
            .unwrap_or_else(|e| panic!("{:?}, {chamfer:?} {proofs:?}: {e:?}", self.line));
        assert!(
            (got - truth).abs() < 1e-5 * truth.max(1.0),
            "{:?}, {chamfer:?} {proofs:?}: {got}, not {truth}",
            self.line
        );
    }

    /// The chamfer of `d` takes what the outline says, exactly and by samples.
    #[track_caller]
    pub(crate) fn holds_at(&self, d: f64) {
        let truth = taken(&self.line, d, d);
        for proofs in BOTH {
            self.holds(Chamfer::Equal(mm(d)), truth, proofs);
        }
    }
}

/// The edge of `body` in `z = 0` with its middle within `tol` of `p`.
fn low_edge(body: &Brep, p: Point2, tol: f64) -> EdgeId {
    let mut at = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let m = curve.point(interval.mid());
            fmath::hypot(m.x - p.x, m.y - p.y) < tol && m.z.abs() < tol
        }
        EdgeShape::Collapsed => false,
    });
    let edge = at.next().unwrap().id();
    assert!(at.next().is_none());
    edge
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the chamfer takes off `body`, which it leaves a clean solid.
pub(crate) fn chamfered(
    body: &Brep,
    edges: &[EdgeId],
    chamfer: Chamfer,
    proofs: Proofs,
) -> Result<f64, InsertError> {
    let size = Size::Chamfer(chamfer);
    blended(
        body,
        edges,
        (size, Section::Chord),
        SurfaceExtension::default(),
        proofs,
    )
}

/// What a blend of this size and section takes off `body`, which it leaves a clean solid.
pub(crate) fn blended(
    body: &Brep,
    edges: &[EdgeId],
    (size, section): (Size, Section),
    surface_extension: SurfaceExtension,
    proofs: Proofs,
) -> Result<f64, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let opts = BlendOptions {
        surface_extension,
        ..BlendOptions::default()
    };
    let out = blend_with(body, &[ask], &opts, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.is_empty(), "{report:?}");
    Ok(vol(body) - vol(&out))
}

/// The outline's sum against the plate in one piece, in closed form, and against the plate built.
#[test]
fn the_whole_edge_is_what_the_outline_says() {
    let whole = Plate::split(&[]);
    for (d, by_hand) in [
        (1.0, 2.17559),
        (2.0, 7.74972),
        (4.0, 25.45645),
        (8.0, 76.08401),
    ] {
        let root = |u: f64| (R * R - u * u).sqrt();
        let disc = |u: f64| 0.5 * (u * root(u) + R * R * fmath::asin(u / R));
        let cube = |u: f64| root(u) * root(u) * root(u) / 3.0;
        let e = d - 6.0;
        let closed =
            0.5 * (LONG + 2.5) * d * d - e * (disc(e) - disc(-6.0)) - (cube(e) - cube(-6.0));
        assert!((closed - by_hand).abs() < 1e-5, "{d}: {closed}");
        assert!((taken(&whole.line, d, d) - closed).abs() < 1e-7, "{d}");
        whole.holds_at(d);
    }
}

/// Sizes 1, 2, 4 and 8 with the joint at 0.5, 2 and 4: 2 at 0.5 took 9.10824 and 4 at 2 took
/// 28.06810.
#[test]
fn an_edge_in_two_pieces_ends_as_one() {
    for joint in [0.5, 2.0, 4.0] {
        let plate = Plate::split(&[joint]);
        for d in [1.0, 2.0, 4.0, 8.0] {
            plate.holds_at(d);
        }
    }
}

/// The end face passes every joint, or only the first.
#[test]
fn an_edge_in_more_pieces_ends_as_one() {
    for joints in [
        &[0.5, 2.0][..],
        &[2.0, 3.0],
        &[1.0, 2.0, 3.0],
        &[0.2, 0.4, 0.6, 4.5],
    ] {
        let plate = Plate::split(joints);
        for d in [0.3, 1.0, 4.0, 8.0] {
            plate.holds_at(d);
        }
    }
}

/// The seam of the arc's cylinder on the boss, and in the part carried on over the chamfer, before
/// the joint, at it and after it.
#[test]
fn the_seam_and_the_side_are_nothing_to_it() {
    for degrees in [0.0, 30.0, 46.0, 60.0, 180.0] {
        for mirror in [false, true] {
            let plate = Plate::new(outline(&[2.0], 0.0), degrees, mirror);
            for d in [1.0, 4.0, 8.0] {
                plate.holds_at(d);
            }
        }
    }
}

/// The end face comes to the joint at `6 - sqrt(22)`: a little less, there, and a little more.
#[test]
fn an_end_face_at_the_joint() {
    let plate = Plate::split(&[2.0]);
    let there = 6.0 - 22.0_f64.sqrt();
    for off in [-1e-3, -1e-4, 0.0, 1e-7, 1e-6, 1e-5, 1e-3] {
        plate.holds_at(there + off);
    }
}

#[test]
fn a_chamfer_of_two_lengths_ends_as_one() {
    for joints in [&[2.0][..], &[0.5, 2.0]] {
        let plate = Plate::split(joints);
        for (out, down) in [(4.0, 2.0), (2.0, 4.0)] {
            let chamfer = Chamfer::Distances {
                along: plate.bottom(),
                first: mm(out),
                second: mm(down),
            };
            for proofs in BOTH {
                plate.holds(chamfer, taken(&plate.line, out, down), proofs);
            }
        }
    }
}

/// The edge turns at the last joint, so its pieces are not one edge. 4 up a slope of 0.2 from 2 took
/// 29.37480 for 25.3883.
#[test]
fn an_edge_that_turns_ends_on_the_face_carried_on() {
    for (joints, slope) in [
        (&[2.0][..], 0.2),
        (&[2.0], -0.2),
        (&[4.5], 1.0),
        (&[2.0], -1.0),
        (&[0.5, 2.0], 0.2),
        (&[1.0, 2.0, 3.0], -0.2),
    ] {
        let plate = Plate::new(outline(joints, slope), 0.0, false);
        for d in [1.0, 2.0, 4.0] {
            plate.holds_at(d);
        }
    }
}

/// Past a turn the edge comes within 0.22 of the arc carried on, which is short of the joint for a
/// chamfer of 0.4. Nothing of the plate ends there, and the second piece is chamfered whole.
#[test]
fn an_end_face_beside_a_later_piece_does_not_cut_it() {
    let plate = Plate::new(outline(&[1.0], 1.0), 0.0, false);
    for d in [0.2, 0.3, 0.4] {
        plate.holds_at(d);
    }
}

/// The turn at `x = 3.96` takes the short pieces before it away from 1.1 off the edge on. The arc comes
/// to the last piece over its mitre there, and to none of the joints before it.
#[test]
fn an_end_face_comes_to_the_last_piece_past_the_short_ones() {
    for slope in [1.39, 0.5] {
        let whole = outline(&[3.96], slope);
        for joints in [&[3.8, 3.96][..], &[3.7, 3.8, 3.96], &[3.6, 3.7, 3.8, 3.96]] {
            for (degrees, mirror) in [(0.0, false), (60.0, true)] {
                let plate = Plate::new(outline(joints, slope), degrees, mirror);
                for d in [3.5, 3.8] {
                    let truth = taken(&whole, d, d);
                    for proofs in BOTH {
                        plate.holds(Chamfer::Equal(mm(d)), truth, proofs);
                    }
                }
            }
        }
    }
}

/// The edge turns by 45 degrees at `(3, 0)` and again at `(3.4, 0.4)`, up a slope of 2. From 0.981 off
/// the edge on the short piece is gone, and the first and the last meet on the mitre they would have at
/// `(3.2, 0)`. The arc comes to that mitre at 1.5527. It was looked for on the two of the short piece
/// alone, which it comes to at 1.64, and what lies behind it was taken with sizes in between.
#[test]
fn an_end_face_comes_to_the_piece_past_one_that_turns_and_ends() {
    let p = Point2::new;
    let line = vec![p(0.0, 0.0), p(3.0, 0.0), p(3.4, 0.4), p(LONG, 3.6)];
    let without = [p(0.0, 0.0), p(3.2, 0.0), p(LONG, 3.6)];
    // how far a mitre leans, on the whole for the short piece
    let half = |a: f64| fmath::tan(0.5 * a);
    let (first, both) = (std::f64::consts::FRAC_PI_4, fmath::atan2(2.0, 1.0));
    let gone = 0.4 * 2.0_f64.sqrt() / (half(first) + half(both - first));
    assert!((gone - 0.981_256).abs() < 1e-6, "{gone}");
    let there = 1.552_677_417;
    for (degrees, mirror) in [(0.0, false), (60.0, true)] {
        let plate = Plate::new(line.clone(), degrees, mirror);
        for d in [1.0, there - 1e-3, there + 1e-3, 1.56, 1.6, 1.63, 1.65, 2.5] {
            // up to `gone` the three pieces, from there on the two
            let truth = taken_under(&line, d, |t| if t < gone { d - t } else { 0.0 })
                + taken_under(&without, d, |t| if t < gone { 0.0 } else { d - t });
            for proofs in BOTH {
                plate.holds(Chamfer::Equal(mm(d)), truth, proofs);
            }
        }
    }
}

/// The mitre of a sharp turn runs from the end face into it and out again: the middle piece's part
/// would fall in two.
#[test]
fn a_piece_the_end_face_parts_is_refused() {
    let plate = Plate::new(outline(&[0.5, 2.0], -1.0), 0.0, false);
    for proofs in BOTH {
        let got = chamfered(&plate.body, &plate.edges, Chamfer::Equal(mm(6.0)), proofs);
        assert!(matches!(got, Err(InsertError::Unrolled { .. })), "{got:?}");
    }
}

/// The plate over `line` with a post of 6.5 on its left side in place of the arc, about an axis
/// through `(-2.5, 6)` that leans by `lean`, and the edges along `line`.
pub(crate) fn on_a_leaning_post(lean: f64, line: &[Point2]) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut around = vec![Point2::new(-2.5, 0.0)];
    around.extend(&line[1..]);
    around.extend([
        Point2::new(LONG, 12.0),
        Point2::new(-2.5, 12.0),
        Point2::new(-2.5, 0.0),
    ]);
    let sides = around
        .windows(2)
        .map(|w| Segment::line(w[0], w[1]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(HIGH));
    let plate = extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let foot = Point3::new(-2.5 + 10.0 * lean, 6.0, -10.0);
    let along = Frame::new(foot, Vec3::new(-lean, 0.0, 1.0), Vec3::X).unwrap();
    let post = cylinder(&along, mm(R), mm(60.0), &mut plain.cx(&doc))
        .unwrap()
        .body;
    let corner = Frame::new(Point3::new(-50.0, -50.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let sides = [mm(100.0), mm(100.0), mm(HIGH)];
    let level = block(&corner, sides, &mut plain.cx(&doc)).unwrap().body;
    let mut op = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body;
    let post = op(&post, &level, BooleanOp::Intersect);
    let body = op(&plate, &post, BooleanOp::Union);
    // (the post meets the edge a little past 0: by 0.05 at the most)
    let edges = line
        .windows(2)
        .map(|w| low_edge(&body, w[0] + (w[1] - w[0]) * 0.5, 0.05))
        .collect();
    (body, edges)
}

/// The post leans, so its section is an ellipse and its seam runs aslant over the chamfer.
#[test]
fn an_end_on_a_leaning_post() {
    for lean in [0.05, -0.2] {
        let whole = on_a_leaning_post(lean, &outline(&[], 0.0));
        let pieces = on_a_leaning_post(lean, &outline(&[1.0, 2.0], 0.0));
        for d in [2.0, 4.0] {
            let chamfer = Chamfer::Equal(mm(d));
            for proofs in BOTH {
                let one = chamfered(&whole.0, &whole.1, chamfer, proofs).unwrap();
                let three = chamfered(&pieces.0, &pieces.1, chamfer, proofs).unwrap();
                assert!((one - three).abs() < 1e-6, "{lean} {d}: {three}, not {one}");
            }
        }
    }
}
