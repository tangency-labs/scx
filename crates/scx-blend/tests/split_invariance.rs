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
use scx_bodyq::{ChainAngles, faces_at, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, Tool, boolean_with, split_faces};
use scx_brep::op::{Cx, MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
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
}

/// What a blend asks.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

/// The base's blend size.
const fn size_of(base: Base) -> f64 {
    match base {
        Base::Box | Base::LBlock | Base::Corner3 | Base::BoxJoin => 4.0,
        Base::CylRim | Base::BossFoot | Base::HalfCyl => 3.0,
        Base::TwoEdges => 6.0,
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
    }
}

/// What a straight edge's blend takes (convex) or adds (concave) per mm of its length.
fn straight(kind: Kind, s: f64) -> f64 {
    match kind {
        Kind::Round => s * s * (1.0 - PI / 4.0),
        Kind::Chamfer => s * s / 2.0,
    }
}

/// The ring a circular edge of radius `big` gains (`concave`) or loses, by Pappus.
fn ring(kind: Kind, s: f64, big: f64, concave: bool) -> f64 {
    let c = match kind {
        Kind::Round => s * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
        Kind::Chamfer => s / 3.0,
    };
    let arm = if concave { big + c } else { big - c };
    2.0 * PI * arm * straight(kind, s)
}

/// The volume every row of `base` blended as `kind` must give: a split leaves the solid.
fn closed(base: Base, kind: Kind) -> f64 {
    let s = size_of(base);
    let cut = straight(kind, s);
    match base {
        Base::Box => 24000.0 - cut * 40.0,
        Base::TwoEdges => 24000.0 - cut * 80.0,
        Base::LBlock => 20000.0 + cut * 40.0,
        Base::CylRim => 4500.0 * PI - ring(kind, s, 15.0, false),
        Base::HalfCyl => (4500.0 * PI - ring(kind, s, 15.0, false)) / 2.0,
        Base::BossFoot => 36000.0 + 1500.0 * PI + ring(kind, s, 10.0, true),
        Base::Corner3 => {
            24000.0
                - match kind {
                    Kind::Round => cut * (90.0 - 3.0 * s) + s * s * s * (1.0 - PI / 6.0),
                    Kind::Chamfer => cut * 90.0 - s * s * s + s * s * s / 4.0,
                }
        }
        Base::BoxJoin => {
            24000.0 - cut * 60.0
                + match kind {
                    Kind::Round => s * s * s * (5.0 / 3.0 - PI / 2.0),
                    Kind::Chamfer => s * s * s / 3.0,
                }
        }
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
        Base::Box | Base::Corner3 | Base::TwoEdges | Base::BoxJoin => {
            block([0.0; 3], [40.0, 30.0, 20.0], doc)
        }
        Base::CylRim => cylinder([0.0; 3], 15.0, 20.0, doc),
        Base::HalfCyl => boolean(
            &cylinder([0.0; 3], 15.0, 20.0, doc),
            &block([0.0, -20.0, -5.0], [20.0, 40.0, 30.0], doc),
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

// ------------------------------------------------------------------------------- running

fn blended(body: &Brep, edges: Vec<EdgeId>, kind: Kind, s: f64) -> Result<Blended, InsertError> {
    let (size, section) = match kind {
        Kind::Round => (Size::Radius(mm(s)), Section::Circle),
        Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord),
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(body, &[ask], cx))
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
}

/// Runs `row`: the unsplit base and the split body blended alike, each to the closed form,
/// Full-clean, with equal areas; or both refused alike.
fn run(row: &Row<'_>) {
    let s = size_of(row.base);
    let want = closed(row.base, row.kind);
    let picks = if row.picks.is_empty() {
        base_picks(row.base)
    } else {
        row.picks
    };
    let body = split_body(row.base, row.splits);
    let got = outcome(blended(&body, picked(&body, picks), row.kind, s));
    let base = base_body(row.base);
    let unsplit = if row.splits.is_empty() {
        None
    } else {
        let edges = picked(&base, base_picks(row.base));
        Some(outcome(blended(&base, edges, row.kind, s)))
    };
    match (&got, &unsplit) {
        (Outcome::Built { volume, .. }, None) => {
            assert!((volume - want).abs() <= 1e-9 * want, "{volume} {want}");
        }
        (Outcome::Built { volume, area }, Some(Outcome::Built { area: a0, .. })) => {
            assert!((volume - want).abs() <= 1e-9 * want, "{volume} {want}");
            assert!((area - a0).abs() <= 1e-9 * a0, "area {area}, unsplit {a0}");
        }
        (Outcome::TooLarge { fits }, Some(Outcome::TooLarge { fits: f0 })) => {
            assert!((fits - f0).abs() <= 1e-9 * f0, "fits {fits}, unsplit {f0}");
        }
        _ => panic!("split: {got:?}, unsplit: {unsplit:?}, closed form {want}"),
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
const HC_E: &[[f64; 3]] = &[[-10.606_601_717_798_213, 10.606_601_717_798_213, 20.0]];

/// The slanted split of the box's top that crosses the rail y = 4 at x = 20.
const SLANT_TOP: Split = split(TOP, [0.0, 2.0, 0.0], [-0.1, 1.0, 0.0]);

macro_rules! rows {
    ($( $(#[$m:meta])* $name:ident: $base:ident, $kind:ident, [$($s:expr),* $(,)?], $picks:expr; )*) => {
        $(
            $(#[$m])*
            #[test]
            fn $name() {
                run(&Row {
                    base: Base::$base,
                    kind: Kind::$kind,
                    splits: &[$($s),*],
                    picks: $picks,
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
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; gap: the pin builds it"]
    cylrim_at_rail_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 17.0], Z)], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; gap: the pin builds it"]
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
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    box_2strips_round: Box, Round, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.5, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    box_2strips_chamfer: Box, Chamfer, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.5, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    box_3strips_round: Box, Round, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 3.0, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    box_3strips_chamfer: Box, Chamfer, [split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 3.0, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    cylrim_2strips_side_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.0], Z)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    cylrim_2strips_side_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.0], Z)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    cylrim_3strips_side_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.2], Z), split(SIDE, [0.0, 0.0, 17.5], Z)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    cylrim_3strips_side_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.2], Z), split(SIDE, [0.0, 0.0, 17.5], Z)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    lblock_2strips_floor_round: LBlock, Round, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 17.5, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    lblock_2strips_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 17.5, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    lblock_3strips_floor_round: LBlock, Round, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    lblock_3strips_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    lblock_2strips_wall_round: LBlock, Round, [split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    lblock_2strips_wall_chamfer: LBlock, Chamfer, [split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], &[];
    #[ignore = "PF2352: a strip in the boss wall band: Unrolled Concave; parity: the pin fails too"]
    bossfoot_2strips_cyl_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 12.0], Z)], &[];
    #[ignore = "PF2352: a strip in the boss wall band: Unrolled Concave; parity: the pin fails too"]
    bossfoot_2strips_cyl_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 12.0], Z)], &[];
    #[ignore = "PF2352: a strip in the boss wall band: Unrolled Concave; parity: the pin fails too"]
    bossfoot_3strips_cyl_round: BossFoot, Round, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 11.8], Z), split(BOSS, [0.0, 0.0, 12.5], Z)], &[];
    #[ignore = "PF2352: a strip in the boss wall band: Unrolled Concave; parity: the pin fails too"]
    bossfoot_3strips_cyl_chamfer: BossFoot, Chamfer, [split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 11.8], Z), split(BOSS, [0.0, 0.0, 12.5], Z)], &[];

    // a slanted split the rail crosses partway
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    box_slant_round: Box, Round, [SLANT_TOP], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); parity: the pin fails too"]
    box_slant_chamfer: Box, Chamfer, [SLANT_TOP], &[];
    #[ignore = "PF2356: the slanted split across both bands: Geom Crossing; parity: the pin fails too"]
    twoedges_slant_both_round: TwoEdges, Round, [split(TOP, [0.0, 2.0, 0.0], [-0.65, 1.0, 0.0])], &[];
    #[ignore = "PF2356: the slanted split across both bands: Geom Crossing; parity: the pin fails too"]
    twoedges_slant_both_chamfer: TwoEdges, Chamfer, [split(TOP, [0.0, 2.0, 0.0], [-0.65, 1.0, 0.0])], &[];
    #[ignore = "PF2354: the slanted split across the rail: PassesOverEndFace; parity: the pin fails too"]
    lblock_slant_floor_round: LBlock, Round, [split(FLOOR, [0.0, 18.0, 0.0], [0.1, 1.0, 0.0])], &[];
    #[ignore = "PF2354: the slanted split across the rail: PassesOverEndFace; parity: the pin fails too"]
    lblock_slant_floor_chamfer: LBlock, Chamfer, [split(FLOOR, [0.0, 18.0, 0.0], [0.1, 1.0, 0.0])], &[];
    #[ignore = "PF2354: the slanted split across the rail: PassesOverEndFace; parity: the pin fails too"]
    lblock_slant_wall_round: LBlock, Round, [split(WALL, [20.0, 0.0, 14.0], [0.1, 0.0, 1.0])], &[];
    #[ignore = "PF2354: the slanted split across the rail: PassesOverEndFace; parity: the pin fails too"]
    lblock_slant_wall_chamfer: LBlock, Chamfer, [split(WALL, [20.0, 0.0, 14.0], [0.1, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    cylrim_slant_side_round: CylRim, Round, [split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    cylrim_slant_side_chamfer: CylRim, Chamfer, [split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    bossfoot_slant_cyl_round: BossFoot, Round, [split(BOSS, [30.0, 30.0, 13.0], [0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2353: a split circle on the cylinder wall: AtSeam; parity: the pin fails too"]
    bossfoot_slant_cyl_chamfer: BossFoot, Chamfer, [split(BOSS, [30.0, 30.0, 13.0], [0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2354: the slanted split across the rail: PassesOverEndFace; parity: the pin fails too"]
    halfcyl_slant_side_round: HalfCyl, Round, [split(HC_SIDE, [-7.5, 0.0, 17.0], [-0.05, 0.0, 1.0])], &[];
    #[ignore = "PF2354: the slanted split across the rail: PassesOverEndFace; parity: the pin fails too"]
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
    #[ignore = "PF2357: a chord of the top in the rim band; gap: the pin builds it"]
    cylrim_chord_chamfer: CylRim, Chamfer, [split(DISC, [13.5, 0.0, 0.0], X)], RIM_E2;
    cylrim_across_top_round: CylRim, Round, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E2;
    cylrim_across_top_chamfer: CylRim, Chamfer, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E2;
    cylrim_across_top_1pick_round: CylRim, Round, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E;
    cylrim_across_top_1pick_chamfer: CylRim, Chamfer, [split(DISC, [5.0, 0.0, 0.0], X)], RIM_E;
    cylrim_two_chords_round: CylRim, Round, [split(DISC, [13.0, 0.0, 0.0], X), split([13.8, 0.0, 20.0], [14.0, 0.0, 0.0], X)], RIM_E2;
    #[ignore = "PF2357: a chord of the top in the rim band; parity: the pin fails too"]
    cylrim_two_chords_chamfer: CylRim, Chamfer, [split(DISC, [13.0, 0.0, 0.0], X), split([13.8, 0.0, 20.0], [14.0, 0.0, 0.0], X)], RIM_E2;

    // two bands
    twoedges_between_bands_round: TwoEdges, Round, [split(TOP, [0.0, 15.0, 0.0], Y)], &[];
    twoedges_between_bands_chamfer: TwoEdges, Chamfer, [split(TOP, [0.0, 15.0, 0.0], Y)], &[];
    twoedges_in_one_band_round: TwoEdges, Round, [split(TOP, [0.0, 3.0, 0.0], Y)], &[];
    twoedges_in_one_band_chamfer: TwoEdges, Chamfer, [split(TOP, [0.0, 3.0, 0.0], Y)], &[];

    // a three-edge corner
    corner3_strip_far_round: Corner3, Round, [split(TOP, [0.0, 6.0, 0.0], Y)], C3_FAR;
    corner3_strip_far_chamfer: Corner3, Chamfer, [split(TOP, [0.0, 6.0, 0.0], Y)], C3_FAR;
    #[ignore = "PF2355: a split vertex in a corner band: TooLarge 1.99; parity: the pin fails too"]
    corner3_strip_top_round: Corner3, Round, [split(TOP, [0.0, 2.0, 0.0], Y)], C3_TOP;
    #[ignore = "PF2355: a split vertex in a corner band: TooLarge 1.99; parity: the pin fails too"]
    corner3_strip_top_chamfer: Corner3, Chamfer, [split(TOP, [0.0, 2.0, 0.0], Y)], C3_TOP;
    #[ignore = "PF2355: a split vertex in a corner band: TooLarge 1.99; parity: the pin fails too"]
    corner3_strip_front_round: Corner3, Round, [split(FRONT, [0.0, 0.0, 18.0], Z)], C3_FRONT;
    #[ignore = "PF2355: a split vertex in a corner band: TooLarge 1.99; parity: the pin fails too"]
    corner3_strip_front_chamfer: Corner3, Chamfer, [split(FRONT, [0.0, 0.0, 18.0], Z)], C3_FRONT;
    corner3_through_vertex_round: Corner3, Round, [split(TOP, [0.0; 3], [1.0, -1.0, 0.0])], &[];
    #[ignore = "PF2355: a split vertex in a corner band: TooLarge 1.99; gap: the pin builds it"]
    corner3_slant_top_round: Corner3, Round, [SLANT_TOP], C3_TOP;
    #[ignore = "PF2355: a split vertex in a corner band: TooLarge 1.99; parity: the pin fails too"]
    corner3_slant_top_chamfer: Corner3, Chamfer, [SLANT_TOP], C3_TOP;

    // a Join
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); gap: the pin builds it"]
    boxjoin_slant_top_round: BoxJoin, Round, [SLANT_TOP], &[];
    #[ignore = "PF2351: a split edge in the band is taken for a rollover (Unrolled Rollover); gap: the pin builds it"]
    boxjoin_slant_top_chamfer: BoxJoin, Chamfer, [SLANT_TOP], &[];
    boxjoin_slant_front_round: BoxJoin, Round, [split(FRONT, [4.0, 0.0, 10.0], [1.0, 0.0, 0.1])], &[];
    #[ignore = "PF2358: the slanted front split at a Join: Overflow Unsettled NoCrossing; parity: the pin fails too"]
    boxjoin_slant_front_chamfer: BoxJoin, Chamfer, [split(FRONT, [4.0, 0.0, 10.0], [1.0, 0.0, 0.1])], &[];
}
