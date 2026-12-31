// Written for solidcorex. Apache-2.0.
// The recipes (bases, splits, picks, sizes and closed forms) follow the split-invariance
// suite of solidcraft-blend-track (github.com/dudedagger42/solidcraft-blend-track, by
// @dudedagger42 and its contributors, Apache-2.0, branch blend-track at daf972716: its
// DESIGN.md 3.1 and EXPERIMENT.md "Recipes"). No code is copied from it; the rows are
// restated here as scx tests.
//! Row `PF2350`: split invariance. A support face split on its own surface leaves the solid
//! as it was, so a round or an equal chamfer of the split body must give the unsplit body's
//! answer: built, the same volume (a closed form here) and area, Full-clean; or refused the
//! same way, naming the same size.
//!
//! A row is a base solid, plane splits of one support face each (`split`: the face through a
//! point, the plane through `origin` with `normal`), the picks (a point on each picked edge
//! after the splits, tangent-chained at 2 degrees as an application picks) and the blend.
//! Units are mm. The closed forms:
//! - a straight edge of length `L` between square planes loses (convex) or gains (concave)
//!   `r^2 (1 - PI/4) L` to a round of radius `r` and `d^2 L / 2` to an equal chamfer `d`;
//! - a circular edge of radius `R` between a plane and a coaxial cylinder, by Pappus: the
//!   round's section `r^2 (1 - PI/4)` has its centroid `r (10 - 3 PI) / (3 (4 - PI))` from
//!   each face and the chamfer's triangle `d^2 / 2` has it `d / 3`, so the ring is `2 PI (R -+
//!   c) A`, less at a convex rim and more at a concave foot;
//! - three rounds at a box corner (the ball): `r^2 (1 - PI/4) (L1 + L2 + L3 - 3 r) + r^3 (1 -
//!   PI/6)` goes; three mitred chamfers: `d^2/2 (L1 + L2 + L3) - d^3 + d^3/4` (inclusion and
//!   exclusion of the three cuts);
//! - two rounds meeting at a box corner whose third edge is not picked: the union of the two
//!   cuts, which overlap in `r^3 (5/3 - PI/2)` (two chamfers: `d^3 / 3`).
//! - a G2 round of `EqualArea` fullness takes the circle's area from every section (its
//!   definition), so on a straight edge between square planes it takes what the round takes;
//! - a two-distance chamfer, `d1` along one face and `d2` along the other, takes the triangle
//!   `d1 d2 / 2` from every section: `d1 d2 L / 2` on a straight edge, and its ring by Pappus
//!   with the centroid a third of the leg square to the cylinder's wall from it.
//!
//! The two-distance rows take `d1` the base's size and `d2` half of it, `d1` along the face
//! of each edge that faces most nearly `toward` (the face the row's splits cut: a box's top,
//! a cylinder's side). The bases with no closed form (a setback corner of unequal rounds, a
//! cylinder's rail joining a straight edge or running into a three-edge corner, and the G2
//! and two-distance corners) hold the split body to the unsplit one: the same volume and
//! area to 1e-9 relative.
//!
//! A row scx does not pass yet is `#[ignore]`d with its PF row, the cause in one line, and
//! whether the pin (probed with the same recipes) builds it (a gap) or fails too (parity).
//! Rows scx builds and the pin does not (a strip in a cylinder's band, a chamfer across the
//! rim's top) are asserted like the rest: truth is the unsplit body, not the pin.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_bodyq::{ChainAngles, edge_middle, face_normal_at, faces_at, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, Tool, boolean_with, split_faces};
use scx_brep::op::{Cx, MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn p3(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

// ------------------------------------------------------------------------------- bases

/// A base solid of the suite.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Base {
    /// The box [0,0,0]-[40,30,20], its top front edge picked.
    Box,
    /// The cylinder of radius 15 and height 20 about z, its top rim picked.
    CylRim,
    /// The box [0,0,0]-[40,30,10] joined with [0,20,10]-[40,30,30], its concave edge picked.
    LBlock,
    /// The plate [0,0,0]-[60,60,10] joined with a cylinder of radius 10, height 15 at
    /// (30, 30, 10), the boss's foot picked.
    BossFoot,
    /// `Box` with the three edges at (0, 0, 20) picked.
    Corner3,
    /// `Box` with its two long top edges picked.
    TwoEdges,
    /// `Box` with the top front edge and the upright edge at the origin picked: a Join.
    BoxJoin,
    /// The half of `CylRim` on x <= 0, its top arc picked.
    HalfCyl,
    /// `Corner3` rounded 4, 4 and 3 (the top front, the top left and the upright edge): a
    /// setback corner.
    Setback3,
    /// The cylinder of radius 10 and height 10 about z less x > 4 (a D prism), its top
    /// corner's chord, upright and arc rounded 2, 2.5 and 3: a setback beside a cylinder.
    DPrism,
    /// `HalfCyl` with its top arc and the top edge of its flat picked: a Join at each end.
    HalfCylJoin,
    /// `HalfCylJoin` and the upright edge at (0, 15): a three-edge corner at one end.
    HalfCyl3,
}

/// What a blend asks.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
    /// A G2 round of `EqualArea` fullness.
    G2,
    /// A two-distance chamfer: the size along the face facing most nearly `toward`, half of
    /// it along the other.
    Chamfer2,
}

/// The base's blend size.
const fn size_of(base: Base) -> f64 {
    match base {
        Base::Box | Base::LBlock | Base::Corner3 | Base::BoxJoin | Base::Setback3 => 4.0,
        Base::CylRim | Base::BossFoot | Base::HalfCyl | Base::HalfCylJoin | Base::HalfCyl3 => 3.0,
        Base::TwoEdges => 6.0,
        Base::DPrism => 2.0,
    }
}

/// The points on the base's picked edges.
const fn base_picks(base: Base) -> &'static [[f64; 3]] {
    match base {
        Base::Box => BOX_E,
        Base::CylRim => RIM_E,
        Base::LBlock => L_E,
        Base::BossFoot => FOOT_E,
        Base::Corner3 => C3_E,
        Base::TwoEdges => TWO_E,
        Base::BoxJoin => BJ_E,
        Base::HalfCyl => HC_E,
        Base::Setback3 => SB_E,
        Base::DPrism => D_E,
        Base::HalfCylJoin => HC_J,
        Base::HalfCyl3 => HC_3,
    }
}

/// The size of each of the base's picks where they differ; empty: the base's size on all.
const fn base_sizes(base: Base) -> &'static [f64] {
    match base {
        Base::Setback3 => SB_SIZES,
        Base::DPrism => D_SIZES,
        _ => &[],
    }
}

/// The direction the face that takes a two-distance chamfer's first distance faces most
/// nearly: a cylinder's side (the face least facing up), else a box's top (or its front, for
/// an edge the top does not bound).
const fn toward(base: Base) -> [f64; 3] {
    match base {
        Base::CylRim | Base::HalfCyl | Base::HalfCylJoin | Base::HalfCyl3 => [-0.1, 0.0, -1.0],
        _ => [0.0, -0.3, 1.0],
    }
}

/// The volume every row of `base` blended as `kind` must give (a split leaves the solid), or
/// `None` where there is no closed form: the row is then held to its unsplit base.
fn closed(base: Base, kind: Kind) -> Option<f64> {
    let s = size_of(base);
    // the section's area, and its centroid's distance from the cylinder's wall
    let (cut, c) = match kind {
        Kind::Round => (
            s * s * (1.0 - PI / 4.0),
            Some(s * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI))),
        ),
        Kind::G2 => (s * s * (1.0 - PI / 4.0), None),
        Kind::Chamfer => (s * s / 2.0, Some(s / 3.0)),
        // the rim's first distance runs down its side, so the leg across the top is s / 2;
        // the foot's runs along the plate
        Kind::Chamfer2 => (
            s * s / 4.0,
            Some(if base == Base::BossFoot {
                s / 3.0
            } else {
                s / 6.0
            }),
        ),
    };
    let corner = |round: f64, chamfer: f64| match kind {
        Kind::Round => Some(round),
        Kind::Chamfer => Some(chamfer),
        Kind::G2 | Kind::Chamfer2 => None,
    };
    match base {
        Base::Box => Some(24000.0 - cut * 40.0),
        Base::TwoEdges => Some(24000.0 - cut * 80.0),
        Base::LBlock => Some(20000.0 + cut * 40.0),
        Base::CylRim => c.map(|c| 4500.0 * PI - 2.0 * PI * (15.0 - c) * cut),
        Base::HalfCyl => c.map(|c| (4500.0 * PI - 2.0 * PI * (15.0 - c) * cut) / 2.0),
        Base::BossFoot => c.map(|c| 36000.0 + 1500.0 * PI + 2.0 * PI * (10.0 + c) * cut),
        Base::Corner3 => corner(
            24000.0 - cut * (90.0 - 3.0 * s) - s * s * s * (1.0 - PI / 6.0),
            24000.0 - cut * 90.0 + s * s * s - s * s * s / 4.0,
        ),
        Base::BoxJoin => corner(
            24000.0 - cut * 60.0 + s * s * s * (5.0 / 3.0 - PI / 2.0),
            24000.0 - cut * 60.0 + s * s * s / 3.0,
        ),
        Base::Setback3 | Base::DPrism | Base::HalfCylJoin | Base::HalfCyl3 => None,
    }
}

fn block(at: [f64; 3], size: [f64; 3], doc: Document) -> Brep {
    let frame = Frame::new(p3(at), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(mm), &doc).unwrap().body
}

fn cylinder(at: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    let frame = Frame::new(p3(at), Vec3::Z, Vec3::X).unwrap();
    made::cylinder(&frame, mm(r), mm(h), &doc).unwrap().body
}

/// `a` `op` `b`, faces on one surface merged across the operands' edges.
fn boolean(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean_with(a, b, op, MergeFaces::AcrossOperandEdges, cx))
        .unwrap()
        .body
}

fn base_body(base: Base) -> Brep {
    let doc = Document::default();
    match base {
        Base::Box | Base::Corner3 | Base::TwoEdges | Base::BoxJoin | Base::Setback3 => {
            block([0.0; 3], [40.0, 30.0, 20.0], doc)
        }
        Base::CylRim => cylinder([0.0; 3], 15.0, 20.0, doc),
        Base::HalfCyl | Base::HalfCylJoin | Base::HalfCyl3 => boolean(
            &cylinder([0.0; 3], 15.0, 20.0, doc),
            &block([0.0, -20.0, -5.0], [20.0, 40.0, 30.0], doc),
            BooleanOp::Subtract,
        ),
        Base::DPrism => boolean(
            &cylinder([0.0; 3], 10.0, 10.0, doc),
            &block([4.0, -11.0, -1.0], [10.0, 22.0, 12.0], doc),
            BooleanOp::Subtract,
        ),
        Base::LBlock => boolean(
            &block([0.0; 3], [40.0, 30.0, 10.0], doc),
            &block([0.0, 20.0, 10.0], [40.0, 10.0, 20.0], doc),
            BooleanOp::Union,
        ),
        Base::BossFoot => boolean(
            &block([0.0; 3], [60.0, 60.0, 10.0], doc),
            &cylinder([30.0, 30.0, 10.0], 10.0, 15.0, doc),
            BooleanOp::Union,
        ),
    }
}

// ------------------------------------------------------------------------------- splits

/// A split of the face through `face_at` by the plane through `origin` with `normal`.
#[derive(Clone, Copy, Debug)]
struct Split {
    face_at: [f64; 3],
    origin: [f64; 3],
    normal: [f64; 3],
}

const fn split(face_at: [f64; 3], origin: [f64; 3], normal: [f64; 3]) -> Split {
    Split {
        face_at,
        origin,
        normal,
    }
}

fn split_by(b: &Brep, s: &Split) -> Brep {
    let on = faces_at(b, p3(s.face_at), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let face = on
        .first()
        .unwrap_or_else(|| panic!("no face at {:?}", s.face_at))
        .1;
    let n = v3(s.normal);
    let hint = if n.x.abs() < 0.9 * n.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    let tool = Surface::Plane(Plane::new(Frame::new(p3(s.origin), n, hint).unwrap()));
    with_cx(|cx| split_faces(b, &[face], &[Tool::Surface(&tool)], cx))
        .unwrap_or_else(|e| panic!("{s:?}: {e:?}"))
        .body
}

fn mass_volume(b: &Brep) -> f64 {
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

fn mass_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The base split by each of `splits`, its solid unchanged.
fn split_body(base: Base, splits: &[Split]) -> Brep {
    let mut b = base_body(base);
    let solid = mass_volume(&b);
    for s in splits {
        b = split_by(&b, s);
    }
    let v = mass_volume(&b);
    assert!(
        (v - solid).abs() <= 1e-11 * solid,
        "split body {v}, base {solid}"
    );
    b
}

// ------------------------------------------------------------------------------- picks

/// The edges through `points` and their tangent chains, as an application picks them.
fn picked(body: &Brep, points: &[[f64; 3]]) -> Vec<EdgeId> {
    let at: Vec<Point3> = points.iter().map(|&p| p3(p)).collect();
    let found = pick_at(
        body,
        &at,
        EntityKind::Edge,
        mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let edges: Vec<EdgeId> = found
        .iter()
        .zip(points)
        .map(|(near, p)| {
            match near
                .iter()
                .min_by(|a, b| a.distance.total_cmp(&b.distance))
                .map(|n| n.entity)
            {
                Some(Entity::Edge(e)) => e,
                other => panic!("no edge through {p:?}: {other:?}"),
            }
        })
        .collect();
    let mut chain = tangent_edge_chain(
        body,
        &edges,
        &[],
        ChainAngles::one(2f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    chain.edges.sort_unstable();
    chain.edges.dedup();
    chain.edges
}

/// The picked edges, each with its size: `size` on every edge when `sizes` is empty, else
/// `sizes[i]` on the chain through `points[i]` (a chain's edges all take one size).
fn picked_sized(body: &Brep, points: &[[f64; 3]], sizes: &[f64], size: f64) -> Vec<(EdgeId, f64)> {
    if sizes.is_empty() {
        return picked(body, points)
            .into_iter()
            .map(|e| (e, size))
            .collect();
    }
    assert_eq!(points.len(), sizes.len());
    let mut out: Vec<(EdgeId, f64)> = Vec::new();
    for (p, &s) in points.iter().zip(sizes) {
        for e in picked(body, &[*p]) {
            match out.iter().find(|(f, _)| *f == e) {
                Some(&(_, t)) => assert!(t == s, "edge {e:?} picked at {t} and {s}"),
                None => out.push((e, s)),
            }
        }
    }
    out
}

/// The face of `edge` whose outward normal at the edge's middle points most nearly along
/// `dir`.
fn face_toward(body: &Brep, edge: EdgeId, dir: [f64; 3]) -> FaceId {
    let mid = edge_middle(body, edge).unwrap();
    let dir = v3(dir);
    body.faces()
        .filter(|f| f.uses().any(|u| u.record().edge == edge))
        .map(|f| {
            let n = face_normal_at(body, f.id(), mid, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap();
            (f.id(), n.dot(dir))
        })
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
        .0
}

// ------------------------------------------------------------------------------- running

/// One ask per size (and, for a two-distance chamfer, per face its first distance runs
/// along), each with its edges.
fn blended(
    body: &Brep,
    edges: &[(EdgeId, f64)],
    kind: Kind,
    toward: [f64; 3],
) -> Result<Blended, InsertError> {
    let mut asks: Vec<BlendAsk> = Vec::new();
    for &(e, s) in edges {
        let (size, section) = match kind {
            Kind::Round => (Size::Radius(mm(s)), Section::Circle),
            Kind::G2 => (
                Size::Radius(mm(s)),
                Section::Smooth {
                    order: SmoothOrder::G2,
                    fullness: Fullness::EqualArea,
                },
            ),
            Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord),
            Kind::Chamfer2 => (
                Size::Chamfer(Chamfer::Distances {
                    first: mm(s),
                    second: mm(s / 2.0),
                    along: face_toward(body, e, toward),
                }),
                Section::Chord,
            ),
        };
        match asks
            .iter_mut()
            .find(|a| a.size == size && a.section == section)
        {
            Some(a) => a.edges.push(e),
            None => asks.push(BlendAsk {
                edges: vec![e],
                size,
                section,
            }),
        }
    }
    with_cx(|cx| blend(body, &asks, cx))
}

/// What a blend gave.
#[derive(Debug)]
enum Outcome {
    Built { volume: f64, area: f64 },
    TooLarge { fits: f64 },
    Refused(#[expect(dead_code, reason = "read through Debug in the failure message")] String),
}

fn outcome(r: Result<Blended, InsertError>) -> Outcome {
    match r {
        Ok(made) => {
            let b = &made.done.body;
            let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
            assert!(
                found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty(),
                "not Full-clean: {:?} {:?} {:?}",
                found.class,
                found.list,
                found.undecided
            );
            Outcome::Built {
                volume: mass_volume(b),
                area: mass_area(b),
            }
        }
        Err(InsertError::TooLarge { fits, .. }) => Outcome::TooLarge { fits },
        Err(e) => Outcome::Refused(format!("{e:?}")),
    }
}

/// A row of the suite.
struct Row<'a> {
    base: Base,
    kind: Kind,
    splits: &'a [Split],
    /// A point on each picked edge after the splits; empty: the base's.
    picks: &'static [[f64; 3]],
    /// The size of each pick where they differ; empty with `picks`: the base's sizes.
    sizes: &'static [f64],
}

/// Runs `row`: the unsplit base and the split body blended alike, each to the closed form
/// (or, with none, to each other), Full-clean, with equal areas; or both refused alike.
fn run(row: &Row<'_>) {
    let s = size_of(row.base);
    let want = closed(row.base, row.kind);
    let dir = toward(row.base);
    let (picks, sizes) = if row.picks.is_empty() {
        (base_picks(row.base), base_sizes(row.base))
    } else {
        (row.picks, row.sizes)
    };
    let body = split_body(row.base, row.splits);
    let edges = picked_sized(&body, picks, sizes, s);
    let got = outcome(blended(&body, &edges, row.kind, dir));
    let unsplit = if row.splits.is_empty() {
        None
    } else {
        let base = base_body(row.base);
        let edges = picked_sized(&base, base_picks(row.base), base_sizes(row.base), s);
        Some(outcome(blended(&base, &edges, row.kind, dir)))
    };
    let close = |v: f64, w: f64, what: &str| {
        assert!((v - w).abs() <= 1e-9 * w.abs(), "{what} {v}, want {w}");
    };
    match (&got, &unsplit) {
        (Outcome::Built { volume, .. }, None) => {
            if let Some(w) = want {
                close(*volume, w, "volume");
            }
        }
        (
            Outcome::Built { volume, area },
            Some(Outcome::Built {
                volume: v0,
                area: a0,
            }),
        ) => {
            close(*volume, want.unwrap_or(*v0), "volume");
            close(*area, *a0, "area (unsplit's)");
        }
        (Outcome::TooLarge { fits }, Some(Outcome::TooLarge { fits: f0 })) => {
            close(*fits, *f0, "fits (unsplit's)");
        }
        _ => panic!("split: {got:?}, unsplit: {unsplit:?}, closed form {want:?}"),
    }
}

// ------------------------------------------------------------------------------- the rows

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

// Face points and picks.
const TOP: [f64; 3] = [20.0, 15.0, 20.0];
const FRONT: [f64; 3] = [20.0, 0.0, 5.0];
const SIDE: [f64; 3] = [0.0, 15.0, 10.0];
const DISC: [f64; 3] = [0.0, 0.0, 20.0];
const FLOOR: [f64; 3] = [20.0, 10.0, 10.0];
const WALL: [f64; 3] = [20.0, 20.0, 20.0];
const BOSS: [f64; 3] = [30.0, 40.0, 20.0];
const HC_SIDE: [f64; 3] = [-15.0, 0.0, 10.0];
const BOX_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
/// The rim at 90 degrees, off the cylinder's seam at 0.
const RIM_E: &[[f64; 3]] = &[[0.0, 15.0, 20.0]];
/// The rim at 90 degrees and at 10 degrees: one point on each piece of a split rim.
const RIM_E2: &[[f64; 3]] = &[
    [0.0, 15.0, 20.0],
    [14.772_116_295_183_121, 2.604_722_665_003_955, 20.0],
];
const L_E: &[[f64; 3]] = &[[20.0, 20.0, 10.0]];
const FOOT_E: &[[f64; 3]] = &[[30.0, 40.0, 10.0]];
const C3_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]];
const C3_TOP: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [0.0, 1.0, 20.0],
];
const C3_FAR: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [0.0, 3.0, 20.0],
];
const C3_FRONT: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [0.0, 0.0, 19.0],
];
const TWO_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [20.0, 30.0, 20.0]];
const BOX_HALVES: &[[f64; 3]] = &[[7.0, 0.0, 20.0], [30.0, 0.0, 20.0]];
const L_HALVES: &[[f64; 3]] = &[[7.0, 20.0, 10.0], [30.0, 20.0, 10.0]];
const BOX_SHORT: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [39.85, 0.0, 20.0]];
const BJ_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 0.0, 10.0]];
const HC_ARC: [f64; 3] = [-10.606_601_717_798_213, 10.606_601_717_798_213, 20.0];
const HC_E: &[[f64; 3]] = &[HC_ARC];
const HC_J: &[[f64; 3]] = &[HC_ARC, [0.0, 0.0, 20.0]];
const HC_3: &[[f64; 3]] = &[HC_ARC, [0.0, 0.0, 20.0], [0.0, 15.0, 10.0]];
/// `Setback3`'s corner: the top front, top left and upright edges, rounded 4, 4 and 3.
const SB_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]];
const SB_SIZES: &[f64] = &[4.0, 4.0, 3.0];
/// `Setback3` with the top front edge split 2 from the corner: both pieces picked.
const SB_NEAR: &[[f64; 3]] = &[
    [1.0, 0.0, 20.0],
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
];
/// `Setback3` with the top front edge split at its far third: both pieces picked.
const SB_FAR: &[[f64; 3]] = &[
    [10.0, 0.0, 20.0],
    [33.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
];
const SB_SPLIT_SIZES: &[f64] = &[4.0, 4.0, 4.0, 3.0];
/// sqrt 84: the D prism's top corner is at (4, sqrt 84, 10).
const D_H: f64 = 9.165_151_389_911_68;
/// The D prism's top chord, the upright at its corner and its top arc.
const D_E: &[[f64; 3]] = &[[4.0, 0.0, 10.0], [4.0, D_H, 5.0], [-10.0, 0.0, 10.0]];
const D_SIZES: &[f64] = &[2.0, 2.5, 3.0];
/// The D prism's top split by the plane x + 2 y = 18, from the chord 2.17 below the corner
/// to the arc 5.83 round it: the corner's spring curve on the top crosses it. Each piece of
/// the chord and of the arc is picked (the arc's by the corner at 85 degrees).
const D_STRIP: &[[f64; 3]] = &[
    [4.0, 0.0, 10.0],
    [4.0, 8.0, 10.0],
    [4.0, D_H, 5.0],
    [-10.0, 0.0, 10.0],
    [0.871_557_427_476_582, 9.961_946_980_917_455, 10.0],
];
const D_STRIP_SIZES: &[f64] = &[2.0, 2.0, 2.5, 3.0, 3.0];

/// The slanted split of the box's top that crosses the rail y = 4 at x = 20.
const SLANT_TOP: Split = split(TOP, [0.0, 2.0, 0.0], [-0.1, 1.0, 0.0]);
/// The slanted split of the half cylinder's side across its rail.
const HC_SLANT: Split = split(HC_SIDE, [-7.5, 0.0, 17.0], [-0.05, 0.0, 1.0]);

macro_rules! rows {
    (@sizes) => { &[] };
    (@sizes $sizes:expr) => { $sizes };
    ($( $(#[$m:meta])* $name:ident: $base:ident, $kind:ident, [$($s:expr),* $(,)?], $picks:expr $(, $sizes:expr)?; )*) => {
        $(
            $(#[$m])*
            #[test]
            fn $name() {
                run(&Row {
                    base: Base::$base,
                    kind: Kind::$kind,
                    splits: &[$($s),*],
                    picks: $picks,
                    sizes: rows!(@sizes $($sizes)?),
                });
            }
        )*
    };
}

rows! {
    // controls: no split
    box_none_round: Box, Round, [], &[];
    box_none_chamfer: Box, Chamfer, [], &[];
    cylrim_none_round: CylRim, Round, [], &[];
    cylrim_none_chamfer: CylRim, Chamfer, [], &[];
    lblock_none_round: LBlock, Round, [], &[];
    lblock_none_chamfer: LBlock, Chamfer, [], &[];
    bossfoot_none_round: BossFoot, Round, [], &[];
    bossfoot_none_chamfer: BossFoot, Chamfer, [], &[];
    corner3_none_round: Corner3, Round, [], &[];
    corner3_none_chamfer: Corner3, Chamfer, [], &[];
    twoedges_none_round: TwoEdges, Round, [], &[];
    twoedges_none_chamfer: TwoEdges, Chamfer, [], &[];
    boxjoin_none_round: BoxJoin, Round, [], &[];
    boxjoin_none_chamfer: BoxJoin, Chamfer, [], &[];
    halfcyl_none_round: HalfCyl, Round, [], &[];
    halfcyl_none_chamfer: HalfCyl, Chamfer, [], &[];

    // a split outside the band
    box_out_round: Box, Round, [split(TOP, [0.0, 8.0, 0.0], Y)], &[];
    box_out_chamfer: Box, Chamfer, [split(TOP, [0.0, 8.0, 0.0], Y)], &[];
    cylrim_out_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 12.0], Z)], &[];
    cylrim_out_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 12.0], Z)], &[];
    lblock_out_round: LBlock, Round, [split(FLOOR, [0.0, 10.0, 0.0], Y)], &[];
    lblock_out_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 10.0, 0.0], Y)], &[];
    bossfoot_out_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 20.0], Z)], &[];
    bossfoot_out_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 20.0], Z)], &[];
    box_2out_round: Box, Round, [split(TOP, [0.0, 8.0, 0.0], Y), split(TOP, [0.0, 12.0, 0.0], Y)], &[];
    box_2out_chamfer: Box, Chamfer, [split(TOP, [0.0, 8.0, 0.0], Y), split(TOP, [0.0, 12.0, 0.0], Y)], &[];
    cylrim_2out_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 12.0], Z), split(SIDE, [0.0, 0.0, 8.0], Z)], &[];
    cylrim_2out_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 12.0], Z), split(SIDE, [0.0, 0.0, 8.0], Z)], &[];

    // a split at the rail, just before it and just past it
    box_at_rail_round: Box, Round, [split(TOP, [0.0, 4.0, 0.0], Y)], &[];
    box_at_rail_chamfer: Box, Chamfer, [split(TOP, [0.0, 4.0, 0.0], Y)], &[];
    box_before_rail_round: Box, Round, [split(TOP, [0.0, 3.999, 0.0], Y)], &[];
    box_before_rail_chamfer: Box, Chamfer, [split(TOP, [0.0, 3.999, 0.0], Y)], &[];
    box_past_rail_round: Box, Round, [split(TOP, [0.0, 4.001, 0.0], Y)], &[];
    box_past_rail_chamfer: Box, Chamfer, [split(TOP, [0.0, 4.001, 0.0], Y)], &[];
    cylrim_at_rail_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 17.0], Z)], &[];
    cylrim_at_rail_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 17.0], Z)], &[];
    lblock_at_rail_round: LBlock, Round, [split(FLOOR, [0.0, 16.0, 0.0], Y)], &[];
    lblock_at_rail_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 16.0, 0.0], Y)], &[];

    // one strip inside the band
    box_1strip_round: Box, Round, [split(TOP, [0.0, 2.0, 0.0], Y)], &[];
    box_1strip_chamfer: Box, Chamfer, [split(TOP, [0.0, 2.0, 0.0], Y)], &[];
    cylrim_1strip_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 18.5], Z)], &[];
    cylrim_1strip_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 18.5], Z)], &[];
    lblock_1strip_floor_round: LBlock, Round, [split(FLOOR, [0.0, 18.0, 0.0], Y)], &[];
    lblock_1strip_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 18.0, 0.0], Y)], &[];
    lblock_1strip_wall_round: LBlock, Round, [split(WALL, [0.0, 0.0, 12.0], Z)], &[];
    lblock_1strip_wall_chamfer: LBlock, Chamfer, [split(WALL, [0.0, 0.0, 12.0], Z)], &[];
    bossfoot_1strip_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 11.5], Z)], &[];
    bossfoot_1strip_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 11.5], Z)], &[];

    // one strip inside the band and one outside
    box_1in_1out_round: Box, Round, [split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 8.0, 0.0], Y)], &[];
    box_1in_1out_chamfer: Box, Chamfer, [split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 8.0, 0.0], Y)], &[];
    lblock_1in_1out_round: LBlock, Round, [split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 10.0, 0.0], Y)], &[];
    lblock_1in_1out_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 10.0, 0.0], Y)], &[];
    bossfoot_1in_1out_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 11.5], Z), split(BOSS, [0.0, 0.0, 18.0], Z)], &[];
    bossfoot_1in_1out_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 11.5], Z), split(BOSS, [0.0, 0.0, 18.0], Z)], &[];

    // two and three strips inside the band
    box_2strips_round: Box, Round, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.5, 0.0], Y)], &[];
    box_2strips_chamfer: Box, Chamfer, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.5, 0.0], Y)], &[];
    box_3strips_round: Box, Round, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 3.0, 0.0], Y)], &[];
    box_3strips_chamfer: Box, Chamfer, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 3.0, 0.0], Y)], &[];
    cylrim_2strips_side_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.0], Z)], &[];
    cylrim_2strips_side_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.0], Z)], &[];
    cylrim_3strips_side_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.2], Z), split(SIDE, [0.0, 0.0, 17.5], Z)], &[];
    cylrim_3strips_side_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.2], Z), split(SIDE, [0.0, 0.0, 17.5], Z)], &[];
    lblock_2strips_floor_round: LBlock, Round, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 17.5, 0.0], Y)], &[];
    lblock_2strips_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 17.5, 0.0], Y)], &[];
    lblock_3strips_floor_round: LBlock, Round, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], &[];
    lblock_3strips_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], &[];
    lblock_2strips_wall_round: LBlock, Round, [split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], &[];
    lblock_2strips_wall_chamfer: LBlock, Chamfer, [split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], &[];
    bossfoot_2strips_cyl_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 12.0], Z)], &[];
    bossfoot_2strips_cyl_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 12.0], Z)], &[];
    bossfoot_3strips_cyl_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 11.8], Z), split(BOSS, [0.0, 0.0, 12.5], Z)], &[];
    bossfoot_3strips_cyl_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 11.8], Z), split(BOSS, [0.0, 0.0, 12.5], Z)], &[];

    // a slanted split the rail crosses partway
    box_slant_round: Box, Round, [SLANT_TOP], &[];
    box_slant_chamfer: Box, Chamfer, [SLANT_TOP], &[];
    twoedges_slant_both_round: TwoEdges, Round, [split(TOP, [0.0, 2.0, 0.0], [-0.65, 1.0, 0.0])], &[];
    twoedges_slant_both_chamfer: TwoEdges, Chamfer, [split(TOP, [0.0, 2.0, 0.0], [-0.65, 1.0, 0.0])], &[];
    lblock_slant_floor_round: LBlock, Round, [split(FLOOR, [0.0, 18.0, 0.0], [0.1, 1.0, 0.0])], &[];
    lblock_slant_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 18.0, 0.0], [0.1, 1.0, 0.0])], &[];
    lblock_slant_wall_round: LBlock, Round, [split(WALL, [20.0, 0.0, 14.0], [0.1, 0.0, 1.0])], &[];
    lblock_slant_wall_chamfer: LBlock, Chamfer, [split(WALL, [20.0, 0.0, 14.0], [0.1, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    cylrim_slant_side_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    cylrim_slant_side_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    bossfoot_slant_cyl_round: BossFoot, Round, [split(BOSS, [30.0, 30.0, 13.0], [0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    bossfoot_slant_cyl_chamfer: BossFoot, Chamfer, [split(BOSS, [30.0, 30.0, 13.0], [0.05, 0.0, 1.0])], &[];
    halfcyl_slant_side_round: HalfCyl, Round, [split(HC_SIDE, [-7.5, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    halfcyl_slant_side_chamfer: HalfCyl, Chamfer, [split(HC_SIDE, [-7.5, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];

    // a split reaching the picked edge
    box_across_round: Box, Round, [split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALVES;
    box_across_chamfer: Box, Chamfer, [split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALVES;
    lblock_across_round: LBlock, Round, [split(FLOOR, [15.0, 0.0, 0.0], X)], L_HALVES;
    lblock_across_chamfer: LBlock, Chamfer, [split(FLOOR, [15.0, 0.0, 0.0], X)], L_HALVES;
    box_across_1pick_round: Box, Round, [split(TOP, [15.0, 0.0, 0.0], X)], &[[30.0, 0.0, 20.0]];
    box_across_1pick_chamfer: Box, Chamfer, [split(TOP, [15.0, 0.0, 0.0], X)], &[[30.0, 0.0, 20.0]];
    box_across_short_round: Box, Round, [split(TOP, [39.7, 0.0, 0.0], X)], BOX_SHORT;
    box_across_short_chamfer: Box, Chamfer, [split(TOP, [39.7, 0.0, 0.0], X)], BOX_SHORT;
    cylrim_chord_round: CylRim, Round, [split(DISC, [13.5, 0.0, 0.0], X)], RIM_E2;
    cylrim_chord_chamfer: CylRim, Chamfer, [split(DISC, [13.5, 0.0, 0.0], X)], RIM_E2;
    cylrim_across_top_round: CylRim, Round, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E2;
    cylrim_across_top_chamfer: CylRim, Chamfer, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E2;
    cylrim_across_top_1pick_round: CylRim, Round, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E;
    cylrim_across_top_1pick_chamfer: CylRim, Chamfer, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E;
    cylrim_two_chords_round: CylRim, Round, [split(DISC, [13.0, 0.0, 0.0], X), split([13.8, 0.0, 20.0], [14.0, 0.0, 0.0], X)], RIM_E2;
    #[ignore = "PF2357: two chords of the top in the rim band: Trim at the second chord once the lens is taken out (was Unrolled Blocked); parity: the pin fails too (TooLarge 0.99)"]
    cylrim_two_chords_chamfer: CylRim, Chamfer, [split(DISC, [13.0, 0.0, 0.0], X), split([13.8, 0.0, 20.0], [14.0, 0.0, 0.0], X)], RIM_E2;

    // two bands
    twoedges_between_bands_round: TwoEdges, Round, [split(TOP, [0.0, 15.0, 0.0], Y)], &[];
    twoedges_between_bands_chamfer: TwoEdges, Chamfer, [split(TOP, [0.0, 15.0, 0.0], Y)], &[];
    twoedges_in_one_band_round: TwoEdges, Round, [split(TOP, [0.0, 3.0, 0.0], Y)], &[];
    twoedges_in_one_band_chamfer: TwoEdges, Chamfer, [split(TOP, [0.0, 3.0, 0.0], Y)], &[];

    // a three-edge corner
    corner3_strip_far_round: Corner3, Round, [split(TOP, [0.0, 6.0, 0.0], Y)], C3_FAR;
    corner3_strip_far_chamfer: Corner3, Chamfer, [split(TOP, [0.0, 6.0, 0.0], Y)], C3_FAR;
    corner3_strip_top_round: Corner3, Round, [split(TOP, [0.0, 2.0, 0.0], Y)], C3_TOP;
    #[ignore = "PF2509: an equal chamfer keeps the split in the corner band (TooLarge 1.99); parity: the pin fails too (BlendFailed)"]
    corner3_strip_top_chamfer: Corner3, Chamfer, [split(TOP, [0.0, 2.0, 0.0], Y)], C3_TOP;
    corner3_strip_front_round: Corner3, Round, [split(FRONT, [0.0, 0.0, 18.0], Z)], C3_FRONT;
    #[ignore = "PF2509: an equal chamfer keeps the split in the corner band (TooLarge 1.99); parity: the pin fails too (BlendFailed)"]
    corner3_strip_front_chamfer: Corner3, Chamfer, [split(FRONT, [0.0, 0.0, 18.0], Z)], C3_FRONT;
    corner3_through_vertex_round: Corner3, Round, [split(TOP, [0.0; 3], [1.0, -1.0, 0.0])], &[];
    corner3_slant_top_round: Corner3, Round, [SLANT_TOP], C3_TOP;
    #[ignore = "PF2509: an equal chamfer keeps the split in the corner band (TooLarge 1.99); parity: the pin fails too (TooLarge 2.21)"]
    corner3_slant_top_chamfer: Corner3, Chamfer, [SLANT_TOP], C3_TOP;

    // a Join
    boxjoin_slant_top_round: BoxJoin, Round, [SLANT_TOP], &[];
    boxjoin_slant_top_chamfer: BoxJoin, Chamfer, [SLANT_TOP], &[];
    boxjoin_slant_front_round: BoxJoin, Round, [split(FRONT, [4.0, 0.0, 10.0], [1.0, 0.0, 0.1])], &[];
    #[ignore = "PF2358: the slanted front split at a Join: Overflow Unsettled NoCrossing; parity: the pin fails too"]
    boxjoin_slant_front_chamfer: BoxJoin, Chamfer, [split(FRONT, [4.0, 0.0, 10.0], [1.0, 0.0, 0.1])], &[];

    // G2 (EqualArea) on a plane's rail: the round's closed form on a straight edge
    box_1strip_g2: Box, G2, [split(TOP, [0.0, 2.0, 0.0], Y)], &[];
    box_slant_g2: Box, G2, [SLANT_TOP], &[];
    box_across_g2: Box, G2, [split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALVES;
    lblock_1strip_floor_g2: LBlock, G2, [split(FLOOR, [0.0, 18.0, 0.0], Y)], &[];
    // G2 into a Join and a three-edge corner: no closed form, held to the unsplit body
    #[ignore = "PF2376: a G2 Join: Mitre Unresolved; parity: the pin builds it invalid"]
    boxjoin_none_g2: BoxJoin, G2, [], &[];
    #[ignore = "PF2376: a G2 Join: Mitre Unresolved (unsplit); parity: the pin fails too"]
    boxjoin_slant_top_g2: BoxJoin, G2, [SLANT_TOP], &[];
    #[ignore = "PF2376: a G2 Join: Mitre Unresolved; parity: the pin builds it invalid"]
    boxjoin_slant_front_g2: BoxJoin, G2, [split(FRONT, [4.0, 0.0, 10.0], [1.0, 0.0, 0.1])], &[];
    #[ignore = "SD245: passes, but takes about 57 s; kept out of CI until it is faster"]
    corner3_none_g2: Corner3, G2, [], &[];
    #[ignore = "SD245: passes (PF2400), but takes about 170 s with its unsplit body; kept out of CI until it is faster"]
    corner3_slant_top_g2: Corner3, G2, [SLANT_TOP], C3_TOP;

    // two distances, the first along the split face
    box_none_chamfer2: Box, Chamfer2, [], &[];
    box_1strip_chamfer2: Box, Chamfer2, [split(TOP, [0.0, 2.0, 0.0], Y)], &[];
    box_slant_chamfer2: Box, Chamfer2, [SLANT_TOP], &[];
    box_across_chamfer2: Box, Chamfer2, [split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALVES;
    lblock_1strip_floor_chamfer2: LBlock, Chamfer2, [split(FLOOR, [0.0, 18.0, 0.0], Y)], &[];
    bossfoot_none_chamfer2: BossFoot, Chamfer2, [], &[];
    bossfoot_1strip_chamfer2: BossFoot, Chamfer2, [split(BOSS, [0.0, 0.0, 11.5], Z)], &[];
    cylrim_none_chamfer2: CylRim, Chamfer2, [], &[];
    cylrim_1strip_chamfer2: CylRim, Chamfer2, [split(SIDE, [0.0, 0.0, 18.5], Z)], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    cylrim_slant_side_chamfer2: CylRim, Chamfer2, [split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    halfcyl_none_chamfer2: HalfCyl, Chamfer2, [], &[];
    halfcyl_slant_side_chamfer2: HalfCyl, Chamfer2, [HC_SLANT], &[];
    boxjoin_none_chamfer2: BoxJoin, Chamfer2, [], &[];
    boxjoin_slant_top_chamfer2: BoxJoin, Chamfer2, [SLANT_TOP], &[];
    #[ignore = "PF2358: the slanted front split at a Join: Overflow Unsettled NoCrossing; parity: the pin fails too"]
    boxjoin_slant_front_chamfer2: BoxJoin, Chamfer2, [split(FRONT, [4.0, 0.0, 10.0], [1.0, 0.0, 0.1])], &[];
    corner3_none_chamfer2: Corner3, Chamfer2, [], &[];
    #[ignore = "PF2351, ruled parity 12-09: a split ending on an asked edge, kept for a chamfer (Unrolled Section); the pin fails too; own_splits for chamfers is PF2509"]
    corner3_slant_top_chamfer2: Corner3, Chamfer2, [SLANT_TOP], C3_TOP;
    halfcyljoin_none_chamfer2: HalfCylJoin, Chamfer2, [], &[];
    halfcyljoin_slant_side_chamfer2: HalfCylJoin, Chamfer2, [HC_SLANT], &[];
    halfcyl3_none_chamfer2: HalfCyl3, Chamfer2, [], &[];
    #[ignore = "PF2374: a Join beside a slanted side split: Corner Turn; parity: the pin fails too"]
    halfcyl3_slant_side_chamfer2: HalfCyl3, Chamfer2, [HC_SLANT], &[];

    // a cylinder's rail joining a straight edge, and running into a three-edge corner
    #[ignore = "SD240: passes, but takes about 57 s (the pin 0.5 s); kept out of CI until it is faster"]
    halfcyljoin_none_round: HalfCylJoin, Round, [], &[];
    halfcyljoin_none_chamfer: HalfCylJoin, Chamfer, [], &[];
    #[ignore = "SD240: passes (PF2375), but takes about 150 s with its unsplit body (the pin 1.1 s); kept out of CI until it is faster"]
    halfcyljoin_slant_side_round: HalfCylJoin, Round, [HC_SLANT], &[];
    halfcyljoin_slant_side_chamfer: HalfCylJoin, Chamfer, [HC_SLANT], &[];
    halfcyl3_none_round: HalfCyl3, Round, [], &[];
    halfcyl3_none_chamfer: HalfCyl3, Chamfer, [], &[];
    #[ignore = "SD244: passes, but takes about 71 s; kept out of CI until it is faster"]
    halfcyl3_slant_side_round: HalfCyl3, Round, [HC_SLANT], &[];
    #[ignore = "PF2374: a Join beside a slanted side split: Corner Turn; parity: the pin fails too"]
    halfcyl3_slant_side_chamfer: HalfCyl3, Chamfer, [HC_SLANT], &[];

    // setback corners: unequal rounds at a box corner, and beside a cylinder
    setback3_none_round: Setback3, Round, [], &[];
    #[ignore = "PF2377: the split body's setback fill refuses (Hole Setback TooLong 1.99); parity: the pin fails too (NoRoom)"]
    setback3_strip_near_round: Setback3, Round, [split(TOP, [2.0, 0.0, 0.0], X)], SB_NEAR, SB_SPLIT_SIZES;
    setback3_split_far_round: Setback3, Round, [split(TOP, [80.0 / 3.0, 0.0, 0.0], X)], SB_FAR, SB_SPLIT_SIZES;
    dprism_none_round: DPrism, Round, [], &[];
    #[ignore = "PF2378: the split body's setback fill refuses (TooLong; the unsplit one is Full-clean); parity: the pin fails too"]
    dprism_strip_round: DPrism, Round, [split([0.0, 0.0, 10.0], [4.0, 7.0, 0.0], [1.0, 2.0, 0.0])], D_STRIP, D_STRIP_SIZES;
}

// ------------------------------------------------------------------------------- seam rows

/// The ball rolled round the rim of a sphere of radius `big` cut flat `h` from its centre,
/// radius `r`: the volume it takes, by Pappus over its section in the meridian plane. The
/// section is bounded by the flat (no share: `dz = 0` along it), the sphere's arc from the
/// ball's foot on it to the rim, and the ball's arc between its feet; its moment about the
/// axis is `\oint rho^2 / 2 dz` round it (Green).
fn sphere_rim_round(big: f64, h: f64, r: f64) -> f64 {
    let (rc, zc) = (((big - r) * (big - r) - (h - r) * (h - r)).sqrt(), h - r);
    // the ball's arc, from its foot on the flat (straight up) to its foot on the sphere
    // (along the centre's ray)
    let ball = |p: f64| {
        let (s, c) = fmath::sin_cos(p);
        r / 2.0 * (rc * rc * s + rc * r * (p + s * c) + r * r * (s - s * s * s / 3.0))
    };
    let foot = fmath::atan2(zc, rc);
    // the sphere's arc, from the ball's foot to the rim
    let sphere = |t: f64| {
        let s = fmath::sin(t);
        big * big * big / 2.0 * (s - s * s * s / 3.0)
    };
    let rim = fmath::atan2(h, (big * big - h * h).sqrt());
    let moment = (ball(foot) - ball(PI / 2.0)) + (sphere(rim) - sphere(foot));
    2.0 * PI * moment.abs()
}

/// A sphere of diameter 30 cut flat 8 from its centre across `axis` on the side `sign`, and
/// a point on the flat's rim off any seam (37 degrees round it).
fn cut_sphere(axis: usize, sign: f64) -> (Brep, [f64; 3]) {
    let doc = Document::default();
    let sphere = made::sphere(&Frame::WORLD, mm(15.0), &doc).unwrap().body;
    let mut origin = [-20.0; 3];
    origin[axis] = if sign > 0.0 { 8.0 } else { -28.0 };
    let mut size = [40.0; 3];
    size[axis] = 20.0;
    let b = boolean(&sphere, &block(origin, size, doc), BooleanOp::Subtract);
    let rim = 161f64.sqrt();
    let (s, c) = fmath::sin_cos(37f64.to_radians());
    let mut pick = [0.0; 3];
    pick[axis] = 8.0 * sign;
    pick[(axis + 1) % 3] = c * rim;
    pick[(axis + 2) % 3] = s * rim;
    (b, pick)
}

/// The cut sphere's flat rim rounded r 2: the sphere less its cap, less the round's ring.
fn seam_sphere(axis: usize, sign: f64) {
    let (b, pick) = cut_sphere(axis, sign);
    let edges = picked_sized(&b, &[pick], &[], 2.0);
    let got = outcome(blended(&b, &edges, Kind::Round, [0.0; 3]));
    let cap = PI * 49.0 * (45.0 - 7.0) / 3.0;
    let want = 4.0 / 3.0 * PI * 3375.0 - cap - sphere_rim_round(15.0, 8.0, 2.0);
    match got {
        Outcome::Built { volume, .. } => {
            assert!((volume - want).abs() <= 1e-9 * want, "{volume} {want}");
        }
        other => panic!("{other:?}, closed form {want}"),
    }
}

/// The rim cylinder with a notch 4 wide and 3 deep at `degrees` round it from its seam, and
/// a point on the rim opposite the notch, off its seam.
fn notched_rim(degrees: f64) -> (Brep, [f64; 3]) {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(degrees.to_radians());
    let notch = block([15.0 * c - 2.0, 15.0 * s - 2.0, 17.0], [4.0, 4.0, 4.0], doc);
    let b = boolean(
        &cylinder([0.0; 3], 15.0, 20.0, doc),
        &notch,
        BooleanOp::Subtract,
    );
    let (ps, pc) = fmath::sin_cos((degrees + 150.0).to_radians());
    (b, [15.0 * pc, 15.0 * ps, 20.0])
}

#[test]
fn seam_sphere_px() {
    seam_sphere(0, 1.0);
}

#[test]
fn seam_sphere_mx() {
    seam_sphere(0, -1.0);
}

#[test]
fn seam_sphere_py() {
    seam_sphere(1, 1.0);
}

#[test]
fn seam_sphere_my() {
    seam_sphere(1, -1.0);
}

#[test]
fn seam_sphere_pz() {
    seam_sphere(2, 1.0);
}

#[test]
fn seam_sphere_mz() {
    seam_sphere(2, -1.0);
}

/// The notched rim rounded r 1 (the rim rows' r 3 is wider than the notch's walls), the
/// notch at 0, 90, 180 and 270 degrees from the cylinder's seam: congruent bodies, so built
/// alike, Full-clean, with equal volumes and areas.
#[test]
fn seam_notch_placements_agree() {
    let got: Vec<(f64, f64)> = [0.0, 90.0, 180.0, 270.0]
        .map(|deg| {
            let (b, pick) = notched_rim(deg);
            let edges = picked_sized(&b, &[pick], &[], 1.0);
            match outcome(blended(&b, &edges, Kind::Round, [0.0; 3])) {
                Outcome::Built { volume, area } => (volume, area),
                other => panic!("notch at {deg}: {other:?}"),
            }
        })
        .to_vec();
    for (i, &(v, a)) in got.iter().enumerate() {
        assert!(
            (v - got[0].0).abs() <= 1e-9 * got[0].0,
            "notch {i}: volume {v}, at 0 {}",
            got[0].0
        );
        assert!(
            (a - got[0].1).abs() <= 1e-9 * got[0].1,
            "notch {i}: area {a}, at 0 {}",
            got[0].1
        );
    }
}

// ------------------------------------------------------------------------------- named sizes

/// A plate [0,0,0]-[60,40,10] with an R 8 round on its top edge at x = 60, joined with a boss
/// of radius 10 and height 15 at (38, 20, 10): the boss's foot comes within 4 of the round's
/// flat side.
fn plate_and_boss() -> Brep {
    let doc = Document::default();
    let plate = block([0.0; 3], [60.0, 40.0, 10.0], doc);
    let edges = picked_sized(&plate, &[[60.0, 20.0, 10.0]], &[], 8.0);
    let rounded = blended(&plate, &edges, Kind::Round, [0.0; 3])
        .unwrap()
        .done
        .body;
    boolean(
        &rounded,
        &cylinder([38.0, 20.0, 10.0], 10.0, 15.0, doc),
        BooleanOp::Union,
    )
}

/// The probe sizes of the named-size rows.
const PROBES: [f64; 4] = [3.0, 4.5, 6.0, 9.0];

/// The boss's foot on [`plate_and_boss`] blended as `kind` at `size`.
fn foot_at(body: &Brep, kind: Kind, size: f64) -> Outcome {
    let edges = picked_sized(body, &[[38.0, 30.0, 10.0]], &[], size);
    outcome(blended(body, &edges, kind, [0.0; 3]))
}

/// The named-size invariant on the boss's foot at `asked`: built (Full-clean), or refused
/// naming a size `s` that builds Full-clean while `s + max(1e-3 s, 1e3 zone)` is refused, and
/// then no probe size above `asked` builds either.
fn named_size_holds(kind: Kind, asked: f64) {
    let body = plate_and_boss();
    match foot_at(&body, kind, asked) {
        Outcome::Built { .. } => {}
        Outcome::TooLarge { fits } => {
            assert!(fits < asked, "names {fits}");
            let built = |s: f64| matches!(foot_at(&body, kind, s), Outcome::Built { .. });
            assert!(built(fits), "names {fits}, which does not build");
            let zone = Document::default().resolution().zone().mm();
            let next = fits + (1e-3 * fits).max(1e3 * zone);
            assert!(!built(next), "names {fits}, but {next} builds");
            for s in PROBES.into_iter().filter(|&s| s > asked) {
                assert!(!built(s), "names {fits}, but {s} builds");
            }
        }
        other @ Outcome::Refused(_) => panic!("{other:?}, naming no size"),
    }
}

macro_rules! named_rows {
    ($( $(#[$m:meta])* $name:ident: $kind:ident, $size:expr; )*) => {
        $(
            $(#[$m])*
            #[test]
            fn $name() {
                named_size_holds(Kind::$kind, $size);
            }
        )*
    };
}

// Row PF2381: from 4.5 the foot's band reaches the R 8 round and rolls on over its smooth
// seam round the closed edge, built. Parity: the pin refuses 4.5 and 6 as TooLarge naming
// 3.99, though 4 and 9 build there; scx builds them, Full-clean. Row PF2404: there the
// round's rails on the boss dip below the foot's height toward the edge's vertex, so their
// pcurves slant across the boss cylinder's box; the smooth joint is banded by a tube, and the
// round's two faces against the boss are decided, not refused as procedural.
named_rows! {
    named_size_round_3: Round, 3.0;
    named_size_round_4_5: Round, 4.5;
    named_size_round_6: Round, 6.0;
    named_size_round_9: Round, 9.0;
    named_size_chamfer_3: Chamfer, 3.0;
    named_size_chamfer_4_5: Chamfer, 4.5;
    named_size_chamfer_6: Chamfer, 6.0;
    named_size_chamfer_9: Chamfer, 9.0;
}

/// Row `PF2381`: the boss's foot at 9 reaches past the plate's top onto the R 8 round beside
/// the foot edge's own vertex. The rails roll on over the smooth seam between the top and the
/// round, round the closed edge to its vertex from both ends (as over a slight crease, row
/// `PF2075`): 12 faces, as the pin's, the round at the pin's volume (ba1011fe0d, the same
/// recipe, a pin-recorded answer) and the chamfer at the held distances' (row `PF1992`).
#[test]
fn foot_at_9_rolls_onto_the_plate_round() {
    let body = plate_and_boss();
    for (kind, want, within) in [
        // the pin's
        (Kind::Round, 29_419.175_362_798, 3e-4),
        // held 9 up the boss and 9 along the plate and on round its edge (D59), integrated apart
        // from both kernels over the radial sections; the pin's fixed offsets give 31258.037694
        (Kind::Chamfer, 31_401.435_918_010, 1e-4),
    ] {
        let edges = picked_sized(&body, &[[38.0, 30.0, 10.0]], &[], 9.0);
        let made = blended(&body, &edges, kind, [0.0; 3]).unwrap();
        assert_eq!(made.done.body.faces().count(), 12);
        let Outcome::Built { volume, .. } = outcome(Ok(made)) else {
            unreachable!()
        };
        assert!(
            (volume - want).abs() <= within,
            "volume {volume} against {want}"
        );
    }
}

/// Row `PF11637`: the boss's foot chamfered by a radius. From 4 on the ball rolls onto the plate's
/// round, and the chord stands where it touches that. The volumes are integrals of the chord's height
/// over its shadow, made apart from the kernel.
#[test]
fn a_foot_chamfered_by_a_radius_stands_where_the_ball_touches_the_plate_round() {
    let body = plate_and_boss();
    let edges = picked_sized(&body, &[[38.0, 30.0, 10.0]], &[], 9.0);
    let picks: Vec<EdgeId> = edges.iter().map(|e| e.0).collect();
    for (r, want) in [
        (4.5, 28_892.654_466),
        (6.0, 29_492.842_819),
        (9.0, 31_258.037_694),
    ] {
        let ask = BlendAsk {
            edges: picks.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Chord,
        };
        let doc = Document::default();
        let made = blend(&body, &[ask], &mut PlainCx::new().cx(&doc));
        let Outcome::Built { volume, .. } = outcome(made) else {
            panic!("{r}: not built");
        };
        assert!(
            (volume - want).abs() <= 1e-4,
            "{r}: {volume} against {want}"
        );
    }
}

/// Row `PF2377`: the setback corner (rounds 4, 4 and 3 at a box corner), Full-clean since its
/// collapsed patch is read by its pole factor (PF2382), has the volume and the area the balls
/// leave: the rounds of 4 past the upright's 3, a tighter corner (row `PF7558`). The area is the
/// volume's rate as every face moves in, `V` a cubic in the move. The pin's 23729.728536208 and
/// 5043.442619 (the pin, probed with this suite's recipe at ba1011fe0d) are its patch's there,
/// which was no ball's until its #42251.
#[test]
fn setback3_has_the_volume_and_the_area_the_balls_leave() {
    // the 40 x 30 x 20 box, its three sharp faces standing, moved in by `t`
    let left = |t: f64| {
        let (x, y, z) = (40.0 - 2.0 * t, 30.0 - 2.0 * t, 20.0 - 2.0 * t);
        let (big, small) = (4.0 - t, 3.0 - t);
        let quarter = 1.0 - core::f64::consts::FRAC_PI_4;
        x * y * z
            - quarter * small * small * z
            - quarter * big * big * (x + y - 2.0 * big)
            - scx_testkit::tight_corner::holds(big, small, core::f64::consts::FRAC_PI_2)
    };
    let slope = (8.0 * (left(-0.5) - left(0.5)) - (left(-1.0) - left(1.0))) / 6.0;
    let body = split_body(Base::Setback3, &[]);
    let edges = picked_sized(&body, SB_E, SB_SIZES, size_of(Base::Setback3));
    let Outcome::Built { volume, area } =
        outcome(blended(&body, &edges, Kind::Round, toward(Base::Setback3)))
    else {
        panic!("setback3 not built");
    };
    let want = left(0.0);
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "{volume} against {want}"
    );
    assert!((area - slope).abs() <= 1e-6, "{area} against {slope}");
}

/// The plane faces and all faces of `base` split by `splits` and blended as `kind` on
/// `picks`, and its outcome.
fn faces_built(
    base: Base,
    splits: &[Split],
    picks: &[[f64; 3]],
    kind: Kind,
) -> ([usize; 2], Outcome) {
    let body = split_body(base, splits);
    let edges = picked_sized(&body, picks, &[], size_of(base));
    let made = blended(&body, &edges, kind, toward(base));
    let faces = made.as_ref().map_or([0, 0], |m| {
        let b = &m.done.body;
        let planes = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count();
        [planes, b.faces().len()]
    });
    (faces, outcome(made))
}

/// Row `PF2357` (the lens, `split_back`): the chord of the rim's top that lies wholly in the
/// chamfer's band, cutting a lens off the top, is taken out for the blend and nothing of it
/// is put back: the unsplit volume, the top one face. The rim keeps its two vertices, but
/// the chamfer is one face past them and past the side's seam (row `PF7072`): four faces, for the
/// pin's six.
#[test]
fn a_chord_in_the_chamfer_band_is_not_put_back() {
    let (faces, got) = faces_built(
        Base::CylRim,
        &[split(DISC, [13.5, 0.0, 0.0], X)],
        RIM_E2,
        Kind::Chamfer,
    );
    let Outcome::Built { volume, .. } = got else {
        panic!("not built: {got:?}");
    };
    let want = closed(Base::CylRim, Kind::Chamfer).unwrap();
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "{volume}, want {want}"
    );
    assert_eq!(faces, [2, 4], "planes, faces");
}

/// Row `PF2357`: a chord across the top, past the chamfer's band, is taken out for the blend
/// and its stretch outside the band put back: the top in two faces, the chamfer in one (row
/// `PF7072`).
#[test]
fn a_chord_across_the_top_is_put_back_outside_the_chamfer_band() {
    let (faces, got) = faces_built(
        Base::CylRim,
        &[split(DISC, [5.0, 0.0, 0.0], X)],
        RIM_E2,
        Kind::Chamfer,
    );
    let Outcome::Built { volume, .. } = got else {
        panic!("not built: {got:?}");
    };
    let want = closed(Base::CylRim, Kind::Chamfer).unwrap();
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "{volume}, want {want}"
    );
    assert_eq!(faces, [3, 5], "planes, faces");
}

/// `box_slant_g2`: the slanted split is taken out for the G2 round and put back
/// (`split_back`); its line is imprinted on the top across the round's rail, a curved NURBS
/// edge. The point placed on that edge through its foot is the pin's sampled drop, so the body
/// records it owing `NurbsEdgeFoot`, as the Boolean records its own feet (row `PF2351`).
#[test]
fn the_slanted_split_put_back_across_a_g2_rail_owes_its_foot() {
    let body = split_body(Base::Box, &[SLANT_TOP]);
    let edges = picked_sized(&body, base_picks(Base::Box), base_sizes(Base::Box), 4.0);
    let made = blended(&body, &edges, Kind::G2, toward(Base::Box)).unwrap();
    let b = &made.done.body;
    assert!(
        b.edges().any(|e| e
            .accuracy()
            .is_some_and(|a| a.basis.owed() == Some(scx_num::cert::Owed::NurbsEdgeFoot))),
        "no edge owes its foot"
    );
}
