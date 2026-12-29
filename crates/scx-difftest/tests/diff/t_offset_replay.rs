// Written for solidcorex. Apache-2.0.
//! The pin's offset, shell and thicken test cases (research 81 PR2: `solidcore-ops`
//! `offset/tests.rs`, `wr_657_offset_splits_corner_vertices.rs` and the tail's offset files)
//! replayed through `scx_offset::{shell, offset_faces, thicken, offset_sheet}` beside the
//! pin's `solidcore_ops::{shell, offset_faces, thicken, offset_sheet}`.
//!
//! **What runs.** Each case is a body described once (a primitive, a Boolean of primitives, a
//! polygon prism, a sheet), built by scx (`scx_make`, `scx_boolean`) and by the pin
//! (`make_box` and the rest, `boolean`), an act (a shell open at named faces, faces moved,
//! a thicken, a sheet offset) and a truth. A face is named by what it is (a plane at a
//! height, the one cone), not by an index, so both sides pick the same face.
//!
//! **The truth.** Every closed form is derived here from the geometry the pin's test
//! comment states (prismatoid and frustum volumes, Pappus, lens areas, integrals by
//! Gauss-Legendre of a closed-form section), never read from either side's result. A case
//! whose pin test asserts a refusal has the truth `Refuse`: any typed refusal is correct.
//!
//! **How a side lands** (`name truth=<vol|refuse> scx=<o> pin=<o>`): `truth` (built, and the
//! volume is the closed form within 1e-6, and for scx the result is a Solid by the checker),
//! `truth!contract` (the volume holds, the checker does not say Solid), `refused:<Name>`
//! (a typed refusal; correct when the truth is `refuse`), `unsupported:<Name>`,
//! `differs:<rel>` (built, and the volume is off by that relative error, or built where a
//! refusal is the truth), `failed:<why>` (a panic, the budget, a defect) or `input:<why>`
//! (the case does not map to this side). An scx build at its truth whose body owes a proof
//! (`Basis::Sampled`) adds ` built sampled owed=<Kind>` at the end of its line (the ledger's
//! case, `cargo xtask sampled-ledger`); it ranks as its landing does.
//!
//! **The gate.** The test fails when a case's scx landing ranks below the one in
//! `offset_replay_count.txt`; a better one prints a note. `SCX_BLESS_OFFSET=1` rewrites the
//! file. The count is deterministic: no timing, relative errors to two digits.
//!
//! **The pin's answers are recorded** (87 QK5, 80 QK10): its landing on each case is read
//! from `offset_pin.txt`, keyed by the pin commit, the case's inputs and the driver source
//! (`pin_cache`). The test never calls the pin: the recorder package `scx-pin-record` builds
//! this file with `cfg(scx_pin_recorder)` (the pin's side below) and writes the record. A
//! moved pin, a changed driver, or a missing or changed case fails and names the command that
//! regenerates it. The landings are compared as live ones were.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};

use super::{boundaries, sampled};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Thicken, offset_faces, offset_sheet, shell, thicken};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

#[cfg(scx_pin_recorder)]
use solidcore_ops as ops;

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec, Pins};

const BLESS: &str = "SCX_BLESS_OFFSET";
const COUNT: &str = include_str!("offset_replay_count.txt");
const COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/offset_replay_count.txt"
);
/// The relative volume both sides are held to (the pin's own claim).
const REL: f64 = 1e-6;

// ---------------------------------------------------------------------------------------
// The case language

/// A body, described once for both sides.
#[derive(Clone, Debug)]
enum Src {
    Box {
        lo: [f64; 3],
        size: [f64; 3],
    },
    Cyl {
        o: [f64; 3],
        r: f64,
        h: f64,
    },
    Cone {
        o: [f64; 3],
        r0: f64,
        r1: f64,
        h: f64,
    },
    Sphere {
        c: [f64; 3],
        r: f64,
    },
    /// A Boolean of two bodies.
    Op(Box<Src>, BooleanOp, Box<Src>),
    /// A polygon (counter-clockwise, in x and y) extruded from `z = 0` to `h`.
    Prism {
        pts: Vec<[f64; 2]>,
        h: f64,
    },
    /// `base` with the listed edges rounded (or chamfered) by `size`.
    Blend {
        base: Box<Src>,
        edges: Edges,
        chamfer: bool,
        size: f64,
    },
    /// A planar sheet: the rectangle `l x h` with its two left corners rounded by `r` (zero
    /// for none), in the plane `z = 0` (scx) or `y = 0` (the pin).
    Plate {
        l: f64,
        h: f64,
        r: f64,
    },
}

fn bx(lo: [f64; 3], size: [f64; 3]) -> Src {
    Src::Box { lo, size }
}
fn cyl(o: [f64; 3], r: f64, h: f64) -> Src {
    Src::Cyl { o, r, h }
}
fn cone(o: [f64; 3], r0: f64, r1: f64, h: f64) -> Src {
    Src::Cone { o, r0, r1, h }
}
fn ball(c: [f64; 3], r: f64) -> Src {
    Src::Sphere { c, r }
}
fn un(a: Src, b: Src) -> Src {
    Src::Op(Box::new(a), BooleanOp::Union, Box::new(b))
}
fn sub(a: Src, b: Src) -> Src {
    Src::Op(Box::new(a), BooleanOp::Subtract, Box::new(b))
}
fn ix(a: Src, b: Src) -> Src {
    Src::Op(Box::new(a), BooleanOp::Intersect, Box::new(b))
}

/// The 30 x 20 x 10 block at the origin.
fn block() -> Src {
    bx([0.0; 3], [30.0, 20.0, 10.0])
}

/// The edges of a body a blend is asked on.
#[derive(Clone, Debug)]
enum Edges {
    All,
    /// The edges that pass through these points.
    Through(Vec<[f64; 3]>),
}

fn rounded(base: Src, edges: Edges, size: f64) -> Src {
    Src::Blend {
        base: Box::new(base),
        edges,
        chamfer: false,
        size,
    }
}
fn chamfered(base: Src, edges: Edges, size: f64) -> Src {
    Src::Blend {
        base: Box::new(base),
        edges,
        chamfer: true,
        size,
    }
}

/// A face, named by what it is.
#[derive(Clone, Copy, Debug)]
enum Pick {
    /// The planar face on `n . x = at` (`n` a unit vector).
    Plane([f64; 3], f64),
    /// The one face on a surface of this kind (`"cone"`, `"cylinder"`, `"sphere"`).
    Kind(&'static str),
    /// The faces on the upright cylinder about the axis through this `(x, y)`: one, or its
    /// pieces where another wall touches it.
    Upright([f64; 2]),
}

impl Pick {
    /// Whether `n` faces are what the pick names.
    const fn takes(self, n: usize) -> bool {
        n == 1 || (n > 1 && matches!(self, Self::Upright(_)))
    }
}

fn z_at(at: f64) -> Pick {
    Pick::Plane([0.0, 0.0, 1.0], at)
}
fn x_at(at: f64) -> Pick {
    Pick::Plane([1.0, 0.0, 0.0], at)
}
fn y_at(at: f64) -> Pick {
    Pick::Plane([0.0, 1.0, 0.0], at)
}

#[derive(Clone, Debug)]
enum Act {
    Shell { open: Vec<Pick>, t: f64 },
    Move { faces: Vec<Pick>, d: f64 },
    Thicken { t: f64, symmetric: bool },
    SheetOffset { d: f64 },
}

#[derive(Clone, Copy, Debug)]
enum Truth {
    Vol(f64),
    /// A body with all its closed forms: volume, boundary area and the face, edge and
    /// vertex counts, volume and area each within `rel` (the zero offset is the input).
    Exact {
        vol: f64,
        area: f64,
        counts: [usize; 3],
        rel: f64,
    },
    Refuse,
}

struct Case {
    name: String,
    src: Src,
    act: Act,
    truth: Truth,
}

fn case(name: &str, src: Src, act: Act, truth: Truth) -> Case {
    Case {
        name: name.to_owned(),
        src,
        act,
        truth,
    }
}

fn shell_of(open: &[Pick], t: f64) -> Act {
    Act::Shell {
        open: open.to_vec(),
        t,
    }
}

// ---------------------------------------------------------------------------------------
// Landings

#[derive(Clone, Debug, PartialEq)]
enum Land {
    Truth {
        contract: bool,
    },
    /// scx's build at its truth whose body owes a proof (`Basis::Sampled`, 04 §1 12-01): it
    /// lands and ranks as `Truth`, and its count line ends `built sampled owed=<Kind>`.
    Sampled {
        contract: bool,
        owed: String,
    },
    Refused(String),
    Unsupported(String),
    Differs(f64),
    Failed(String),
    Input(String),
}

impl Land {
    fn text(&self) -> String {
        match self {
            Self::Truth { contract: true } | Self::Sampled { contract: true, .. } => {
                "truth".to_owned()
            }
            Self::Truth { contract: false }
            | Self::Sampled {
                contract: false, ..
            } => "truth!contract".to_owned(),
            Self::Refused(n) => format!("refused:{n}"),
            Self::Unsupported(n) => format!("unsupported:{n}"),
            Self::Differs(e) => format!("differs:{e:.1e}"),
            Self::Failed(w) => format!("failed:{w}"),
            Self::Input(w) => format!("input:{w}"),
        }
    }

    /// Where the landing stands against the truth: higher is further on.
    fn rank(text: &str, truth_refuse: bool) -> u8 {
        let head = text.split(':').next().unwrap_or("");
        match head {
            "truth" => 6,
            "truth!contract" => 5,
            "refused" if truth_refuse => 6,
            "unsupported" => 4,
            "refused" => 3,
            "differs" => 2,
            "failed" => 1,
            _ => 0,
        }
    }
}

/// The stable name of an error's Debug text: the variant chain without payloads.
fn name_of(debug: &str) -> String {
    let mut out = String::new();
    let chars = debug.chars();
    for c in chars {
        match c {
            '(' => out.push('.'),
            c if c.is_alphanumeric() || c == '_' => out.push(c),
            _ => break,
        }
    }
    out.trim_end_matches('.').to_owned()
}

fn judge(truth: Truth, got: Result<f64, Land>) -> Land {
    match (truth, got) {
        (_, Err(l)) => l,
        (Truth::Vol(want) | Truth::Exact { vol: want, .. }, Ok(v)) => {
            let e = (v - want).abs() / want.abs().max(1.0);
            if e <= REL {
                Land::Truth { contract: true }
            } else {
                Land::Differs(e)
            }
        }
        (Truth::Refuse, Ok(_)) => Land::Differs(1.0),
    }
}

// ---------------------------------------------------------------------------------------
// scx's side

fn doc() -> Document {
    Document::default()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn frame_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .expect("a frame")
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

fn plate_outline(l: f64, h: f64, r: f64) -> Vec<Segment> {
    if r == 0.0 {
        return polygon(&[[0.0, 0.0], [l, 0.0], [l, h], [0.0, h]]);
    }
    let ccw = Sense::Forward;
    vec![
        Segment::line(p2(r, 0.0), p2(l, 0.0)),
        Segment::line(p2(l, 0.0), p2(l, h)),
        Segment::line(p2(l, h), p2(r, h)),
        Segment::arc(p2(r, h - r), p2(r, h), p2(0.0, h - r), ccw),
        Segment::line(p2(0.0, h - r), p2(0.0, r)),
        Segment::arc(p2(r, r), p2(0.0, r), p2(r, 0.0), ccw),
    ]
}

/// The edges of `b` within a hair of `p`, by the curve sampled over its interval.
fn edges_through_scx(b: &Brep, p: [f64; 3]) -> Vec<scx_brep::EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => (0..=4096).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                let q = curve.point(t);
                ((q.x - p[0]).powi(2) + (q.y - p[1]).powi(2) + (q.z - p[2]).powi(2)).sqrt() < 0.05
            }),
            _ => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn build_scx(s: &Src) -> Result<Brep, String> {
    let d = doc();
    let e = |e: scx_make::MakeError| format!("{e:?}");
    Ok(match s {
        Src::Box { lo, size } => {
            scx_make::block(&frame_at(*lo), size.map(mm), &mut PlainCx::new().cx(&d))
                .map_err(e)?
                .body
        }
        Src::Cyl { o, r, h } => {
            scx_make::cylinder(&frame_at(*o), mm(*r), mm(*h), &mut PlainCx::new().cx(&d))
                .map_err(e)?
                .body
        }
        Src::Cone { o, r0, r1, h } => {
            scx_make::cone(
                &frame_at(*o),
                [mm(*r0), mm(*r1)],
                mm(*h),
                &mut PlainCx::new().cx(&d),
            )
            .map_err(e)?
            .body
        }
        Src::Sphere { c, r } => {
            scx_make::sphere(&frame_at(*c), mm(*r), &mut PlainCx::new().cx(&d))
                .map_err(e)?
                .body
        }
        Src::Op(a, op, b) => {
            let (a, b) = (build_scx(a)?, build_scx(b)?);
            with_cx(|cx| scx_boolean::boolean(&a, &b, *op, cx))
                .map_err(|e| format!("boolean {e:?}"))?
                .body
        }
        Src::Prism { pts, h } => {
            let region = Region::new(polygon(pts), vec![], d.resolution())
                .map_err(|e| format!("region {e:?}"))?;
            scx_make::extrude(
                &region,
                &frame_at([0.0; 3]),
                scx_make::Span::new(mm(0.0), mm(*h)),
                &mut PlainCx::new().cx(&d),
            )
            .map_err(e)?
            .body
        }
        Src::Blend {
            base,
            edges,
            chamfer,
            size,
        } => {
            let base = build_scx(base)?;
            let ids: Vec<scx_brep::EdgeId> = match edges {
                Edges::All => base.edges().map(scx_brep::Edge::id).collect(),
                Edges::Through(ps) => {
                    let mut out = Vec::new();
                    for p in ps {
                        let near = edges_through_scx(&base, *p);
                        match near.as_slice() {
                            [one] => out.push(*one),
                            _ => return Err(format!("{} edges through {p:?}", near.len())),
                        }
                    }
                    out
                }
            };
            let ask = scx_blend::BlendAsk {
                edges: ids,
                size: if *chamfer {
                    scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(mm(*size)))
                } else {
                    scx_blend::Size::Radius(mm(*size))
                },
                section: if *chamfer {
                    scx_surface::blend::Section::Chord
                } else {
                    scx_surface::blend::Section::Circle
                },
            };
            with_cx(|cx| {
                scx_blend::blend_with(&base, &[ask], &scx_blend::BlendOptions::default(), cx)
            })
            .map_err(|e| format!("blend {e:?}"))?
            .done
            .body
        }
        Src::Plate { l, h, r } => {
            let region = Region::new(plate_outline(*l, *h, *r), vec![], d.resolution())
                .map_err(|e| format!("region {e:?}"))?;
            scx_make::sheet(&[region], &frame_at([0.0; 3]), &mut PlainCx::new().cx(&d))
                .map_err(e)?
                .body
        }
    })
}

/// The faces of `b` a pick names (scx).
fn faces_scx(b: &Brep, pick: Pick) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match (pick, f.surface()) {
            (Pick::Plane(n, at), Surface::Plane(pl)) => {
                let (o, z) = (pl.frame().origin(), pl.frame().z().as_vec());
                let s = n[0] * z.x + n[1] * z.y + n[2] * z.z;
                let h = n[0] * o.x + n[1] * o.y + n[2] * o.z;
                s.abs() > 1.0 - 1e-9 && (h - at).abs() < 1e-6
            }
            (Pick::Kind("cone"), Surface::Cone(_))
            | (Pick::Kind("cylinder"), Surface::Cylinder(_))
            | (Pick::Kind("sphere"), Surface::Sphere(_)) => true,
            (Pick::Upright([x, y]), Surface::Cylinder(c)) => {
                let o = c.frame().origin();
                (o.x - x).abs() < 1e-6 && (o.y - y).abs() < 1e-6
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn picked_scx(b: &Brep, pick: Pick) -> Result<Vec<FaceId>, Land> {
    let v = faces_scx(b, pick);
    if pick.takes(v.len()) {
        Ok(v)
    } else {
        Err(Land::Input(format!("{} faces for {pick:?}", v.len())))
    }
}

fn vol_scx(b: &Brep) -> Result<f64, Land> {
    volume(
        b,
        RelAccuracy::new(1e-9).expect("accuracy"),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| Land::Failed(format!("volume {}", name_of(&format!("{e:?}")))))
}

/// An exact body: its counts, volume and area each to `rel` (judged on their own, not at the
/// pin's `REL`).
fn judge_exact(out: &Brep, vol: f64, area: f64, counts: [usize; 3], rel: f64, solid: bool) -> Land {
    let got = [out.faces().len(), out.edges().len(), out.vertices().len()];
    let acc = RelAccuracy::new(1e-12).expect("accuracy");
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = match volume(out, acc, &mut scratch, &mut budget, &stop) {
        Ok(e) => e.value,
        Err(e) => return Land::Failed(format!("volume {}", name_of(&format!("{e:?}")))),
    };
    let a = match scx_mass::area(out, acc, &mut scratch, &mut budget, &stop) {
        Ok(e) => e.value,
        Err(e) => return Land::Failed(format!("area {}", name_of(&format!("{e:?}")))),
    };
    let (ev, ea) = ((v - vol).abs() / vol, (a - area).abs() / area);
    if std::env::var("SCX_OFFSET_ONLY").is_ok() {
        eprintln!("exact: counts {got:?} vol {v:e} err {ev:e} area {a:e} err {ea:e} solid {solid}");
    }
    if got != counts {
        Land::Failed(format!("counts {got:?} want {counts:?}"))
    } else if ev <= rel && ea <= rel {
        Land::Truth { contract: solid }
    } else {
        Land::Differs(ev.max(ea))
    }
}

fn land_err(e: &OffsetError) -> Land {
    let n = name_of(&format!("{e:?}"));
    match e {
        OffsetError::Unsupported(_) => Land::Unsupported(n),
        OffsetError::Exhausted | OffsetError::Stopped | OffsetError::Defect(_) => Land::Failed(n),
        _ => Land::Refused(n),
    }
}

fn run_scx(c: &Case) -> Land {
    let body = match build_scx(&c.src) {
        Ok(b) => b,
        Err(w) => return Land::Input(format!("build {}", name_of(&w))),
    };
    let result = match &c.act {
        Act::Shell { open, t } => {
            let mut ids = Vec::new();
            for &p in open {
                match picked_scx(&body, p) {
                    Ok(f) => ids.extend(f),
                    Err(l) => return l,
                }
            }
            with_cx(|cx| shell(&body, &ids, mm(*t), Join::Extend, cx)).map(|d| d.body)
        }
        Act::Move { faces, d } => {
            let mut asks = Vec::new();
            for &p in faces {
                match picked_scx(&body, p) {
                    Ok(f) => asks.extend(f.into_iter().map(|f| (f, mm(*d)))),
                    Err(l) => return l,
                }
            }
            with_cx(|cx| offset_faces(&body, &asks, Join::Extend, cx)).map(|d| d.body)
        }
        Act::Thicken { t, symmetric } => {
            let how = if *symmetric {
                Thicken::Both {
                    out: mm(t / 2.0),
                    inside: mm(t / 2.0),
                }
            } else {
                Thicken::Out(mm(*t))
            };
            with_cx(|cx| thicken(&body, how, Join::Extend, cx)).map(|d| d.body)
        }
        Act::SheetOffset { d } => {
            with_cx(|cx| offset_sheet(&body, mm(*d), Join::Extend, cx)).map(|d| d.body)
        }
    };
    let out = match result {
        Ok(b) => b,
        Err(e) => return land_err(&e),
    };
    boundaries::look(&out);
    let solid = with_cx(|cx| scx_check::check(&out, cx, Scope::Import))
        .map(|f| f.class == Class::Solid)
        .unwrap_or(false);
    if let Truth::Exact {
        vol,
        area,
        counts,
        rel,
    } = c.truth
    {
        return sampled_at_truth(&out, judge_exact(&out, vol, area, counts, rel, solid));
    }
    let land = match judge(c.truth, vol_scx(&out)) {
        Land::Truth { .. } => Land::Truth { contract: solid },
        l => l,
    };
    sampled_at_truth(&out, land)
}

/// `land` as [`Land::Sampled`] where it is at the truth and `out` owes a proof; a Sampled
/// build off its truth keeps its landing (`differs`), which the gate ranks below.
fn sampled_at_truth(out: &Brep, land: Land) -> Land {
    match (land, sampled::owed(out)) {
        (Land::Truth { contract }, Some(o)) => Land::Sampled {
            contract,
            owed: sampled::words(o),
        },
        (l, _) => l,
    }
}

// ---------------------------------------------------------------------------------------
// The pin's side: built by the recorder only (`cfg(scx_pin_recorder)`, 80 QK10)

// pin driver: begin
#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::*;

    fn fixes() {
        ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
            .expect("fixes");
    }

    fn v2(x: f64, y: f64) -> cad_values::Vec2 {
        cad_values::Vec2::new(x, y)
    }

    fn build_pin(s: &Src) -> Result<ops::Body, String> {
        let e = |e: ops::Error| format!("{e:?}");
        Ok(match s {
            Src::Box { lo, size } => ops::make_box(*lo, *size).map_err(e)?,
            Src::Cyl { o, r, h } => ops::make_cylinder(*o, *r, *h).map_err(e)?,
            Src::Cone { o, r0, r1, h } => ops::make_cone(*o, *r0, *r1, *h).map_err(e)?,
            Src::Sphere { c, r } => ops::make_sphere(*c, *r).map_err(e)?,
            Src::Op(a, op, b) => {
                let (a, b) = (build_pin(a)?, build_pin(b)?);
                let pop = match op {
                    BooleanOp::Union => ops::BooleanOp::Union,
                    BooleanOp::Subtract => ops::BooleanOp::Subtract,
                    BooleanOp::Intersect => ops::BooleanOp::Intersect,
                };
                ops::boolean::boolean(a, b, pop)
                    .map_err(e)?
                    .ok_or_else(|| "empty".to_owned())?
            }
            Src::Prism { pts, h } => {
                let pts: Vec<_> = pts.iter().map(|p| v2(p[0], p[1])).collect();
                let region = cad_values::Region2 {
                    outer: cad_values::Loop2::polygon(&pts),
                    holes: vec![],
                };
                ops::prism::extrude_planar_regions(&cad_values::Plane::XY, &[region], 0.0, *h)
                    .map_err(e)?
            }
            Src::Blend {
                base,
                edges,
                chamfer,
                size,
            } => {
                let base = build_pin(base)?;
                let ids: Vec<usize> = match edges {
                    Edges::All => (0..base.counts().map_err(e)?[1]).collect(),
                    Edges::Through(ps) => {
                        use solidcore_record::brep::Curve as C;
                        let (record, _) = base.to_record().map_err(e)?;
                        let mut out = Vec::new();
                        for p in ps {
                            let near: Vec<usize> = record
                                .edges
                                .iter()
                                .enumerate()
                                .filter(|(_, ed)| {
                                    (0..=4096).any(|i| {
                                        let t = f64::from(i) / 4096.0;
                                        let q = match &ed.curve {
                                            C::Line { start, end } => [0, 1, 2]
                                                .map(|m| start[m] + t * (end[m] - start[m])),
                                            C::Circle { frame, radius } => {
                                                let (sn, cs) = (t * 2.0 * PI).sin_cos();
                                                [0, 1, 2].map(|m| {
                                                    frame.origin[m]
                                                        + radius
                                                            * (cs * frame.x_axis[m]
                                                                + sn * frame.y_axis[m])
                                                })
                                            }
                                            _ => return false,
                                        };
                                        (0..3).map(|m| (q[m] - p[m]).powi(2)).sum::<f64>().sqrt()
                                            < 0.05
                                    })
                                })
                                .map(|(i, _)| i)
                                .collect();
                            match near.as_slice() {
                                [one] => out.push(*one),
                                _ => return Err(format!("{} edges through {p:?}", near.len())),
                            }
                        }
                        out
                    }
                };
                let sizes = vec![*size; ids.len()];
                let kind = if *chamfer {
                    ops::Blend::Chamfer
                } else {
                    ops::Blend::Round
                };
                ops::blend(&base, kind, &ids, &sizes, &[], ops::Corners::Filled).map_err(e)?;
                base
            }
            Src::Plate { l, h, r } => {
                use ops::sweep::Curve;
                let line = |a: [f64; 2], b: [f64; 2]| Curve::Line {
                    start: [a[0], 0.0, a[1]],
                    end: [b[0], 0.0, b[1]],
                };
                let (l, h, r) = (*l, *h, *r);
                let curves = if r == 0.0 {
                    vec![
                        line([0.0, 0.0], [l, 0.0]),
                        line([l, 0.0], [l, h]),
                        line([l, h], [0.0, h]),
                        line([0.0, h], [0.0, 0.0]),
                    ]
                } else {
                    let corner = |c: [f64; 2], from: [f64; 3]| Curve::Arc {
                        center: [c[0], 0.0, c[1]],
                        axis: [0.0, 1.0, 0.0],
                        reference: from,
                        radius: r,
                        start: 0.0,
                        end: PI / 2.0,
                    };
                    vec![
                        line([l, 0.0], [r, 0.0]),
                        corner([r, r], [0.0, 0.0, -1.0]),
                        line([0.0, r], [0.0, h - r]),
                        corner([r, h - r], [-1.0, 0.0, 0.0]),
                        line([r, h], [l, h]),
                        line([l, h], [l, 0.0]),
                    ]
                };
                ops::sweep::planar_faces(&curves).map_err(e)?
            }
        })
    }

    /// The record indices of the faces a pick names (the pin).
    fn faces_pin(record: &solidcore_record::brep::Brep, pick: Pick) -> Vec<usize> {
        use solidcore_record::brep::Surface as S;
        record
            .faces
            .iter()
            .enumerate()
            .filter(|(_, f)| match (pick, &f.surface) {
                (
                    Pick::Plane(n, at),
                    S::Plane {
                        origin,
                        u_axis,
                        v_axis,
                    },
                ) => {
                    let m = [
                        u_axis[1] * v_axis[2] - u_axis[2] * v_axis[1],
                        u_axis[2] * v_axis[0] - u_axis[0] * v_axis[2],
                        u_axis[0] * v_axis[1] - u_axis[1] * v_axis[0],
                    ];
                    let len = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
                    let s = (n[0] * m[0] + n[1] * m[1] + n[2] * m[2]) / len;
                    let h = n[0] * origin[0] + n[1] * origin[1] + n[2] * origin[2];
                    s.abs() > 1.0 - 1e-9 && (h - at).abs() < 1e-6
                }
                (Pick::Kind("cone"), S::Cone { .. })
                | (Pick::Kind("cylinder"), S::Cylinder { .. })
                | (Pick::Kind("sphere"), S::Sphere { .. }) => true,
                (Pick::Upright([x, y]), S::Cylinder { frame, .. }) => {
                    (frame.origin[0] - x).abs() < 1e-6 && (frame.origin[1] - y).abs() < 1e-6
                }
                _ => false,
            })
            .map(|(i, _)| i)
            .collect()
    }

    pub fn run_pin(c: &Case) -> Land {
        fixes();
        let body = match build_pin(&c.src) {
            Ok(b) => b,
            Err(w) => return Land::Input(format!("build {}", name_of(&w))),
        };
        let picks = |ps: &[Pick]| -> Result<(Vec<usize>, ops::Order), Land> {
            let (record, order) = body
                .to_record()
                .map_err(|e| Land::Input(format!("record {}", name_of(&format!("{e:?}")))))?;
            let mut ids = Vec::new();
            for &p in ps {
                let v = faces_pin(&record, p);
                if !p.takes(v.len()) {
                    return Err(Land::Input(format!("{} faces for {p:?}", v.len())));
                }
                ids.extend(v);
            }
            Ok((ids, order))
        };
        let r = match &c.act {
            Act::Shell { open, t } => match picks(open) {
                Ok((ids, o)) => ops::shell(&body, &o, &ids, *t),
                Err(l) => return l,
            },
            Act::Move { faces, d } => match picks(faces) {
                Ok((ids, o)) => ops::offset_faces(&body, &o, &ids, *d),
                Err(l) => return l,
            },
            Act::Thicken { t, symmetric } => ops::thicken(&body, *t, *symmetric),
            Act::SheetOffset { d } => ops::offset_sheet(&body, *d),
        };
        match r {
            Err(e) => Land::Refused(name_of(&format!("{e:?}"))),
            Ok(()) => judge(
                c.truth,
                body.volume(1e-8)
                    .map_err(|e| Land::Failed(format!("volume {}", name_of(&format!("{e:?}"))))),
            ),
        }
    }
}
// pin driver: end

// ---------------------------------------------------------------------------------------
// Closed forms

/// `f` over `[a, b]` by 5-point Gauss-Legendre on 400 pieces after `x = a + (b - a)(3u^2 -
/// 2u^3)`, which makes an integrand that vanishes as a power 3/2 at an end (a lens opening
/// from a point) smooth in `u`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    if b <= a {
        return 0.0;
    }
    let s = (10.0_f64 / 7.0).sqrt();
    let inner = (5.0 - 2.0 * s).sqrt() / 3.0;
    let outer = (5.0 + 2.0 * s).sqrt() / 3.0;
    let w_inner = (322.0 + 13.0 * 70.0_f64.sqrt()) / 900.0;
    let w_outer = (322.0 - 13.0 * 70.0_f64.sqrt()) / 900.0;
    let nodes = [
        (-outer, w_outer),
        (-inner, w_inner),
        (0.0, 128.0 / 225.0),
        (inner, w_inner),
        (outer, w_outer),
    ];
    let pieces = 400;
    let mut sum = 0.0;
    for k in 0..pieces {
        let (u0, u1) = (k as f64 / pieces as f64, (k + 1) as f64 / pieces as f64);
        let (mid, half) = ((u0 + u1) / 2.0, (u1 - u0) / 2.0);
        for (x, w) in nodes {
            let u = mid + half * x;
            let at = a + (b - a) * (3.0 * u * u - 2.0 * u * u * u);
            let dx = (b - a) * (6.0 * u - 6.0 * u * u);
            sum += w * half * dx * f(at);
        }
    }
    sum
}

/// The area of the disc of radius `r` beyond a chord `d` from its centre.
fn disc_segment(r: f64, d: f64) -> f64 {
    if d >= r {
        0.0
    } else if d <= -r {
        PI * r * r
    } else {
        r * r * (d / r).acos() - d * (r * r - d * d).sqrt()
    }
}

/// The area two discs of radii `a` and `b`, centres `d` apart, share.
fn discs_overlap(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        let m = a.min(b);
        return PI * m * m;
    }
    let ca = ((d * d + a * a - b * b) / (2.0 * d * a)).acos();
    let cb = ((d * d + b * b - a * a) / (2.0 * d * b)).acos();
    a * a * (ca - ca.sin() * ca.cos()) + b * b * (cb - cb.sin() * cb.cos())
}

/// A frustum `pi h/3 (R^2 + R r + r^2)`.
fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// The ball of radius `r` below the plane `z` above its centre.
fn ball_below(r: f64, z: f64) -> f64 {
    PI / 3.0 * (r + z) * (r + z) * (2.0 * r - z)
}

/// A convex polytope `{x : n . x <= d}` of unit normals: the volume by the divergence
/// theorem over the faces, each face the vertices on its plane (every triple of planes that
/// meets inside all the others) ordered round their centroid.
fn polytope(planes: &[([f64; 3], f64)]) -> f64 {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut verts: Vec<[f64; 3]> = Vec::new();
    let n = planes.len();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let ((a, da), (b, db), (c, dc)) = (planes[i], planes[j], planes[k]);
                let det = dot(a, cross(b, c));
                if det.abs() < 1e-9 {
                    continue;
                }
                let (bc, ca, ab) = (cross(b, c), cross(c, a), cross(a, b));
                let x = [0, 1, 2].map(|m| (da * bc[m] + db * ca[m] + dc * ab[m]) / det);
                if planes.iter().all(|&(p, d)| dot(p, x) <= d + 1e-9)
                    && !verts
                        .iter()
                        .any(|v| (0..3).all(|m| (v[m] - x[m]).abs() < 1e-9))
                {
                    verts.push(x);
                }
            }
        }
    }
    let mut total = 0.0;
    for &(nrm, d) in planes {
        let on: Vec<[f64; 3]> = verts
            .iter()
            .copied()
            .filter(|&v| (dot(nrm, v) - d).abs() < 1e-9)
            .collect();
        if on.len() < 3 {
            continue;
        }
        let m = on.len() as f64;
        let c = [0, 1, 2].map(|i| on.iter().map(|v| v[i]).sum::<f64>() / m);
        // An in-plane frame.
        let seed = if nrm[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u = cross(nrm, seed);
        let ul = dot(u, u).sqrt();
        let u = u.map(|x| x / ul);
        let w = cross(nrm, u);
        let mut ang: Vec<(f64, [f64; 3])> = on
            .iter()
            .map(|&v| {
                let r = [v[0] - c[0], v[1] - c[1], v[2] - c[2]];
                (dot(r, w).atan2(dot(r, u)), v)
            })
            .collect();
        ang.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut area = 0.0;
        for i in 0..ang.len() {
            let (p, q) = (ang[i].1, ang[(i + 1) % ang.len()].1);
            let (p, q) = (
                [0, 1, 2].map(|m| p[m] - c[m]),
                [0, 1, 2].map(|m| q[m] - c[m]),
            );
            area += dot(nrm, cross(p, q)) / 2.0;
        }
        total += d * area.abs() / 3.0;
    }
    total
}

/// The faces of the 30 x 20 x 10 block (`n . x <= d`) and the chamfer planes of the
/// edges (pairs of face indices) chamfered by 2.
fn chamfered_planes(edges: &[(usize, usize)]) -> Vec<([f64; 3], f64)> {
    let faces: [([f64; 3], f64); 6] = [
        ([-1.0, 0.0, 0.0], 0.0),
        ([1.0, 0.0, 0.0], 30.0),
        ([0.0, -1.0, 0.0], 0.0),
        ([0.0, 1.0, 0.0], 20.0),
        ([0.0, 0.0, -1.0], 0.0),
        ([0.0, 0.0, 1.0], 10.0),
    ];
    let mut v = faces.to_vec();
    let s = 2.0_f64.sqrt();
    for &(i, j) in edges {
        let (a, b) = (faces[i], faces[j]);
        v.push((
            [0, 1, 2].map(|m| (a.0[m] + b.0[m]) / s),
            (a.1 + b.1 - 2.0) / s,
        ));
    }
    v
}

/// A shell's volume over `planes`: the body less its cavity (the planes moved in by `-t`,
/// the `open` plane indices left), or for `t > 0` the grown body (planes moved out, `open`
/// left) less the body.
fn polytope_shell(planes: &[([f64; 3], f64)], open: &[usize], t: f64) -> f64 {
    let shifted: Vec<([f64; 3], f64)> = planes
        .iter()
        .enumerate()
        .map(|(i, &(n, d))| (n, if open.contains(&i) { d } else { d + t }))
        .collect();
    if t < 0.0 {
        polytope(planes) - polytope(&shifted)
    } else {
        polytope(&shifted) - polytope(planes)
    }
}

/// The body's faces `n . x = d` moved by `t` (outward positive).
fn polytope_offset(planes: &[([f64; 3], f64)], t: f64) -> f64 {
    polytope(&planes.iter().map(|&(n, d)| (n, d + t)).collect::<Vec<_>>())
}

// ---------------------------------------------------------------------------------------
// The cases

fn cases() -> Vec<Case> {
    let mut v = Vec::new();
    cases_block(&mut v);
    cases_cylinder(&mut v);
    cases_thin(&mut v);
    cases_curved(&mut v);
    cases_moves(&mut v);
    cases_countersink(&mut v);
    cases_sheets(&mut v);
    cases_hostile(&mut v);
    cases_chamfers(&mut v);
    cases_rounded(&mut v);
    cases_tail(&mut v);
    v
}

const ABC: f64 = 6000.0;

/// `a_block_shells_to_its_closed_forms`, `a_wall_with_no_room_is_refused_before_the_kernel`,
/// `the_top_moves_out`: the 30 x 20 x 10 block.
fn cases_block(v: &mut Vec<Case>) {
    let top = z_at(10.0);
    v.push(case(
        "block-shell-in-2-open-top",
        block(),
        shell_of(&[top], -2.0),
        Truth::Vol(ABC - 26.0 * 16.0 * 8.0),
    ));
    v.push(case(
        "block-shell-in-2-closed",
        block(),
        shell_of(&[], -2.0),
        Truth::Vol(ABC - 26.0 * 16.0 * 6.0),
    ));
    v.push(case(
        "block-shell-out-1-open-top",
        block(),
        shell_of(&[top], 1.0),
        Truth::Vol(32.0 * 22.0 * 11.0 - ABC),
    ));
    v.push(case(
        "block-shell-in-15-open-top-no-room",
        block(),
        shell_of(&[top], -15.0),
        Truth::Refuse,
    ));
    v.push(case(
        "block-top-moves-in-10-no-room",
        block(),
        Act::Move {
            faces: vec![top],
            d: -10.0,
        },
        Truth::Refuse,
    ));
    v.push(case(
        "block-top-moves-out-2",
        block(),
        Act::Move {
            faces: vec![top],
            d: 2.0,
        },
        Truth::Vol(ABC + 2.0 * 600.0),
    ));
    // The L-shaped prism shelled: scx's own test, here beside the pin.
    let ell = Src::Prism {
        pts: vec![
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ],
        h: 10.0,
    };
    v.push(case(
        "ell-prism-shell-in-2-open-top",
        ell,
        shell_of(&[top], -2.0),
        Truth::Vol(300.0 * 10.0 - (16.0 * 6.0 + 6.0 * 10.0) * 8.0),
    ));
}

/// `a_cylinder_shells_open_at_its_top`.
fn cases_cylinder(v: &mut Vec<Case>) {
    let c = cyl([0.0; 3], 5.0, 10.0);
    v.push(case(
        "cylinder-r5-h10-shell-in-1-open-top",
        c,
        shell_of(&[z_at(10.0)], -1.0),
        Truth::Vol(PI * 25.0 * 10.0 - PI * 16.0 * 9.0),
    ));
}

/// The thin features: `a_feature_narrower_than_twice_the_wall_stays_solid`,
/// `pins_as_thin_as_the_wall_come_off_together_and_stay_solid`,
/// `a_thin_pin_on_a_cut_balls_cap_stays_solid`,
/// `a_thin_boss_touching_its_faces_rim_is_refused_without_winding_its_footprint`.
fn cases_thin(v: &mut Vec<Case>) {
    v.push(case(
        "pin-on-cylinder-shell-in-0.18-closed",
        un(cyl([0.0; 3], 1.5, 4.0), cyl([0.0, 0.0, 4.0], 0.15, 1.2)),
        shell_of(&[], -0.18),
        Truth::Vol(PI * 2.25 * 4.0 + PI * 0.0225 * 1.2 - PI * 1.32_f64.powi(2) * 3.64),
    ));
    v.push(case(
        "boss-on-block-shell-in-1.2-closed",
        un(block(), bx([14.0, 9.0, 10.0], [2.0, 2.0, 3.0])),
        shell_of(&[], -1.2),
        Truth::Vol(ABC + 12.0 - 27.6 * 17.6 * 7.6),
    ));
    let mut b = block();
    for x in [8.0, 15.0, 22.0] {
        b = un(b, cyl([x, 10.0, 10.0], 0.5, 2.0));
    }
    v.push(case(
        "three-pins-on-block-shell-in-0.5-closed",
        b,
        shell_of(&[], -0.5),
        Truth::Vol(ABC + 3.0 * PI * 0.25 * 2.0 - 29.0 * 19.0 * 9.0),
    ));
    let cut_ball = || {
        sub(
            ball([0.0; 3], 50.0),
            bx([-60.0, -60.0, 30.0], [120.0, 120.0, 40.0]),
        )
    };
    v.push(case(
        "pin-on-cut-ball-cap-shell-in-3-closed",
        un(cut_ball(), cyl([0.0, 0.0, 30.0], 2.0, 10.0)),
        shell_of(&[], -3.0),
        Truth::Vol(PI * 6400.0 * 70.0 / 3.0 + PI * 4.0 * 10.0 - PI * 5476.0 * 67.0 / 3.0),
    ));
    v.push(case(
        "boss-touching-rim-r70-on-r600-shell-in-72-closed",
        un(
            cyl([0.0; 3], 600.0, 2400.0),
            cyl([530.0, 0.0, 2400.0], 70.0, 140.0),
        ),
        shell_of(&[], -72.0),
        // The boss touches the rim, and the wall reaches through it: it stays solid, the
        // cavity the body's alone (the pin's #23121; 80 `PM1-3b-bce as built`).
        Truth::Vol(PI * 360_000.0 * 2400.0 + PI * 4900.0 * 140.0 - PI * 528.0 * 528.0 * 2256.0),
    ));
    // `a_cut_balls_cap_moves_out_within_the_sphere` and the refusal past the sphere.
    v.push(case(
        "cut-ball-cap-moves-out-10",
        cut_ball(),
        Act::Move {
            faces: vec![z_at(30.0)],
            d: 10.0,
        },
        Truth::Vol(ball_below(50.0, 40.0)),
    ));
    v.push(case(
        "cut-ball-cap-moves-out-25-past-the-sphere",
        cut_ball(),
        Act::Move {
            faces: vec![z_at(30.0)],
            d: 25.0,
        },
        Truth::Refuse,
    ));
}

/// The curved shells with an integral truth: `a_cones_side_broken_through_by_a_hole_...`,
/// `a_lens_whose_offset_is_empty_leaves_the_shell`,
/// `a_frustum_on_a_ledge_tangent_into_its_wall_shells_closed`.
fn cases_curved(v: &mut Vec<Case>) {
    // The cone r 100 to r (100 - 200 tan 18) over 200, a hole r 5 from z = 150 through the top
    // at 32 from the axis, shelled 2 in and open at the bottom.
    let t18 = 18.0_f64.to_radians().tan();
    let top = 100.0 - 200.0 * t18;
    let (c, s) = (85.0_f64.to_radians().cos(), 85.0_f64.to_radians().sin());
    let body = sub(
        cone([0.0; 3], 100.0, top, 200.0),
        cyl([32.0 * c, 32.0 * s, 150.0], 5.0, 51.0),
    );
    let inside = |z: f64| 100.0 - z * t18 - 2.0 / 18.0_f64.to_radians().cos();
    let out = (100.0 - 2.0 / 18.0_f64.to_radians().cos() - 39.0) / t18;
    let section = |z: f64| PI * inside(z).powi(2);
    let notch = |z: f64| discs_overlap(inside(z), 7.0, 32.0);
    let cavity =
        integral(0.0, 198.0, section) - integral(148.0, out, notch) - integral(out, 198.0, notch);
    // The hole's disc leaves the cone's section where the cone's radius drops below 37
    // (BO29: the first truth took the whole disc up to the top, 29 mm^3 too much).
    let breaks = (100.0 - 37.0) / t18;
    let hole = |z: f64| discs_overlap(100.0 - z * t18, 5.0, 32.0);
    let whole =
        frustum(100.0, top, 200.0) - PI * 25.0 * (breaks - 150.0) - integral(breaks, 200.0, hole);
    v.push(case(
        "cone-side-broken-by-a-hole-shell-in-2-open-bottom",
        body,
        shell_of(&[z_at(0.0)], -2.0),
        Truth::Vol(whole - cavity),
    ));

    // The slotted frustum: r 10 to r 4 over 20, the half-space y > 6.8 cut away up to z = 10.
    let slotted = || {
        sub(
            cone([0.0; 3], 10.0, 4.0, 20.0),
            bx([-20.0, 6.8, -1.0], [40.0, 20.0, 11.0]),
        )
    };
    let core = |t: f64| {
        let radius = |z: f64| 10.0 - 0.3 * z - t * 1.09_f64.sqrt();
        let (bottom, top) = (radius(t), radius(20.0 - t));
        let wall = 6.8 - t;
        let parts = (10.0 - t * 1.09_f64.sqrt() - wall) / 0.3;
        PI / 3.0 * (20.0 - 2.0 * t) * (bottom * bottom + bottom * top + top * top)
            - integral(t, (10.0 + t).min(parts), |z| disc_segment(radius(z), wall))
    };
    for t in [1.0, 0.1] {
        v.push(case(
            &format!("slotted-frustum-lens-shell-in-{t}-closed"),
            slotted(),
            shell_of(&[], -t),
            Truth::Vol(core(0.0) - core(t)),
        ));
    }

    // The frustum on a ledge, tangent into its wall (a union of a cone, a cylinder and a box).
    let (tan, cos) = (0.017_455_064_928_217_585_f64, 0.999_847_695_156_391_3_f64);
    let (r, h, len) = (27.5, 30.0, 69.94);
    let ledge = || {
        un(
            un(cone([0.0; 3], r, r + h * tan, h), cyl([0.0, 0.0, -h], r, h)),
            bx([-r, 0.0, -h], [2.0 * r, len, h]),
        )
    };
    let topr = r + h * tan;
    let whole = frustum(r, topr, h) + (PI * r * r / 2.0 + 2.0 * r * len) * h;
    for t in [0.5, 1.0, 2.0] {
        let wall = r - t;
        let inner = |z: f64| r + z * tan - t / cos;
        let cube = |z: f64| inner(z).powi(3);
        let squared = |z0: f64, z1: f64| (cube(z1) - cube(z0)) / (3.0 * tan);
        let z1 = t * (1.0 / cos - 1.0) / tan;
        let cavity = (PI * wall * wall / 2.0 + 2.0 * wall * len) * (h - 2.0 * t)
            + PI * wall * wall / 2.0 * (z1 + t)
            + PI / 2.0 * squared(-t, z1)
            + PI * squared(z1, h);
        v.push(case(
            &format!("frustum-on-ledge-shell-in-{t}-open-end-and-lid"),
            ledge(),
            shell_of(&[y_at(len), z_at(h)], -t),
            Truth::Vol(whole - cavity),
        ));
    }
}

/// The face moves: the countersink's cone is below.
fn cases_moves(_v: &mut Vec<Case>) {}

/// `a_countersinks_cone_moves_*`, `a_ring_beside_a_countersinks_cone_*`,
/// `a_ringed_countersinks_cone_moves_within_the_ring`.
fn cases_countersink(v: &mut Vec<Case>) {
    let sunk = |base: f64| {
        let b = bx([-20.0, -15.0, -3.0], [40.0, 30.0, 16.0]);
        let b = sub(b, cyl([0.0, 0.0, -5.0], 2.0, 20.0));
        let b = sub(b, cyl([0.0, 0.0, -3.0], 4.0, 4.5));
        sub(b, cone([0.0, 0.0, 1.5], base, 2.0, 2.0))
    };
    let volume_of = |base: f64| {
        19200.0
            - 64.0 * PI
            - 54.0 * PI
            - (2.0 * PI * (base * base + 2.0 * base + 4.0) / 3.0 - 8.0 * PI)
    };
    let mv = |d: f64| Act::Move {
        faces: vec![Pick::Kind("cone")],
        d,
    };
    let r2 = 2.0_f64.sqrt();
    v.push(case(
        "countersink-cone-moves-in-2",
        sunk(4.0),
        mv(-2.0),
        Truth::Vol(volume_of(4.0) - 12.0 * PI * 2.0 * r2),
    ));
    for d in [1.0, 1.4, 1.5, 2.0, 2.9, 3.0, 3.1, 3.18] {
        v.push(case(
            &format!("countersink-cone-moves-out-{d}"),
            sunk(4.0),
            mv(d),
            Truth::Vol(volume_of(4.0) + 12.0 * PI * d * r2),
        ));
    }
    // Past the well's foot (d > 4.5 / sqrt 2) the moved cone meets the block's floor before
    // the well's wall, which closes (OF10's ruling, 80 "OF16 as built"): the block less the
    // hole and the frustum under it, radius 8.5 - d sqrt 2 on the floor to 2, height
    // 6.5 - d sqrt 2.
    let (h, base) = (6.5 - 3.5 * r2, 8.5 - 3.5 * r2);
    v.push(case(
        "countersink-cone-moves-out-3.5-past-the-wells-foot",
        sunk(4.0),
        mv(3.5),
        Truth::Vol(
            19200.0 - 64.0 * PI - (PI * h / 3.0 * (base * base + 2.0 * base + 4.0) - 4.0 * PI * h),
        ),
    ));
    let side = (1.99_f64 * 1.99 + 4.0).sqrt();
    let (sin, cos, tan) = (1.99 / side, 2.0 / side, 1.99 / 2.0);
    // Moved 2 into the material, past 0.01 cos θ, the ring between the cone and the well
    // closes and is left out (pin #25602, its test
    // `a_ring_beside_a_countersinks_cone_that_the_move_closes_is_left_out`): the moved cone
    // meets the well r 4 at `z_m = 1.5 + (δ / cos θ - 0.01) / tan θ` and the hole a height
    // `2 / tan θ` above, so the block loses the hole, the annulus r 2 to 4 up to `z_m` and the
    // frustum r 4 to 2 above it less its core. Until 303f928276 this was refused naming the
    // ring. Moved 2 or 4 off the material the cone itself closes at 2 sin θ: refused.
    let z_m = 1.5 + (2.0 / cos - 0.01) / tan;
    v.push(case(
        "ringed-countersink-cone-moves--2-closes-a-face",
        sunk(3.99),
        mv(-2.0),
        Truth::Vol(19200.0 - 64.0 * PI - 12.0 * PI * (z_m + 3.0) - 16.0 / 3.0 * PI * 2.0 / tan),
    ));
    for d in [2.0, 4.0] {
        v.push(case(
            &format!("ringed-countersink-cone-moves-{d}-closes-a-face"),
            sunk(3.99),
            mv(d),
            Truth::Refuse,
        ));
    }
    let delta = 0.005;
    let (r, rho) = (3.99_f64, 3.99 + delta / cos);
    let removed = 2.0
        * PI
        * (delta / sin * (r * r - 4.0) / 2.0
            + (rho * (rho * rho - r * r) / 2.0 - (rho.powi(3) - r.powi(3)) / 3.0) / tan);
    v.push(case(
        "ringed-countersink-cone-moves-in-0.005-within-the-ring",
        sunk(3.99),
        mv(-delta),
        Truth::Vol(volume_of(3.99) - removed),
    ));
}

/// `a_plate_thickens_and_offsets`, `a_plate_with_round_corners_thickens_to_its_prism`,
/// `a_ball_offsets_as_a_sheet`.
fn cases_sheets(v: &mut Vec<Case>) {
    for sym in [false, true] {
        v.push(case(
            &format!("plate-30x20-thicken-2-symmetric-{sym}"),
            Src::Plate {
                l: 30.0,
                h: 20.0,
                r: 0.0,
            },
            Act::Thicken {
                t: 2.0,
                symmetric: sym,
            },
            Truth::Vol(1200.0),
        ));
    }
    let (l, h) = (30.0, 40.0);
    for r in [16.0, 17.0, 18.0] {
        let area = l * h - 2.0 * (1.0 - PI / 4.0) * r * r;
        for t in [2.0, 104.0] {
            for sym in [false, true] {
                v.push(case(
                    &format!("plate-round-corners-r{r}-thicken-{t}-symmetric-{sym}"),
                    Src::Plate { l, h, r },
                    Act::Thicken { t, symmetric: sym },
                    Truth::Vol(area * t),
                ));
            }
        }
    }
    v.push(case(
        "ball-r10-offsets-out-2-as-a-sheet",
        ball([0.0; 3], 10.0),
        Act::SheetOffset { d: 2.0 },
        Truth::Vol(4.0 / 3.0 * PI * 1728.0),
    ));
    v.push(case(
        "ball-r10-offsets-in-10-to-its-centre",
        ball([0.0; 3], 10.0),
        Act::SheetOffset { d: -10.0 },
        Truth::Refuse,
    ));
}

/// `hostile_arguments_are_refused`: not a number is refused by each of the four operations,
/// a solid is not thickened, and a zero wall (`shell`, `thicken`) has no solid. Two rulings
/// differ from the pin (04, OF12): a zero distance in `offset_faces` and `offset_sheet` is
/// the input body, and 2e6 mm builds where it meets its closed form.
fn cases_hostile(v: &mut Vec<Case>) {
    // The closed forms. A zero distance is the input: the 30 x 20 x 10 block, 6 faces, 12
    // edges, 8 vertices, area 2 (600 + 300 + 200). At 2e6 the faces move out and meet at
    // sharp corners (`Join::Extend`): a box of each side + 2 t.
    let boxed = |t: f64| {
        let (a, b, c) = (30.0 + 2.0 * t, 20.0 + 2.0 * t, 10.0 + 2.0 * t);
        (a * b * c, 2.0 * (a * b + b * c + c * a))
    };
    let exact = |vol: f64, area: f64, rel: f64| Truth::Exact {
        vol,
        area,
        counts: [6, 12, 8],
        rel,
    };
    let big = 2e6;
    let (bv, ba) = boxed(big);
    // The shell of the closed block outward: the outer box with the block as its cavity, two
    // shells, so 12 faces, 24 edges and 16 vertices.
    let shell_big = Truth::Exact {
        vol: bv - 6000.0,
        area: ba + 2200.0,
        counts: [12, 24, 16],
        rel: 1e-9,
    };
    // The top face moved out: a prism 30 x 20 x (10 + t).
    let top_big = exact(600.0 * (10.0 + big), 1200.0 + 100.0 * (10.0 + big), 1e-9);
    let input = exact(6000.0, 2200.0, 1e-12);
    for (label, t) in [("0", 0.0), ("nan", f64::NAN), ("2e6", big)] {
        let (shell_truth, move_truth, sheet_truth) = match label {
            "0" => (Truth::Refuse, input, input),
            "2e6" => (shell_big, top_big, exact(bv, ba, 1e-9)),
            _ => (Truth::Refuse, Truth::Refuse, Truth::Refuse),
        };
        v.push(case(
            &format!("hostile-shell-{label}"),
            block(),
            shell_of(&[], t),
            shell_truth,
        ));
        v.push(case(
            &format!("hostile-offset-faces-{label}"),
            block(),
            Act::Move {
                faces: vec![z_at(10.0)],
                d: t,
            },
            move_truth,
        ));
        v.push(case(
            &format!("hostile-thicken-{label}"),
            block(),
            Act::Thicken {
                t,
                symmetric: false,
            },
            Truth::Refuse,
        ));
        v.push(case(
            &format!("hostile-offset-sheet-{label}"),
            block(),
            Act::SheetOffset { d: t },
            sheet_truth,
        ));
    }
    v.push(case(
        "hostile-thicken-a-solid",
        block(),
        Act::Thicken {
            t: 2.0,
            symmetric: false,
        },
        Truth::Refuse,
    ));
}

/// `wr_657_offset_splits_corner_vertices.rs`: the 30 x 20 x 10 box with edges 0 (the top
/// edge at x = 30), 9 (the top edge at y = 0) and 8 (the upright edge at x = 30, y = 0)
/// chamfered 2, then every edge chamfered; shelled and offset. Each body is convex: the truth
/// is the volume of the faces' half-spaces moved by the distance (an open face stays).
fn cases_chamfers(v: &mut Vec<Case>) {
    // Face indices of `chamfered_planes`: -x 0, +x 1, -y 2, +y 3, -z 4, +z 5; the chamfers
    // follow in the order given.
    let e0 = (1, 5);
    let e9 = (2, 5);
    let e8 = (1, 2);
    let mid0 = [30.0, 10.0, 10.0];
    let mid9 = [15.0, 0.0, 10.0];
    let mid8 = [30.0, 0.0, 5.0];
    let s2 = 2.0_f64.sqrt();
    let c0 = Pick::Plane([1.0 / s2, 0.0, 1.0 / s2], 38.0 / s2);
    let c9 = Pick::Plane([0.0, -1.0 / s2, 1.0 / s2], 8.0 / s2);
    let c8 = Pick::Plane([1.0 / s2, -1.0 / s2, 0.0], 28.0 / s2);

    let two = chamfered_planes(&[e0, e9]);
    let body2 = || chamfered(block(), Edges::Through(vec![mid0, mid9]), 2.0);
    // (name, open face (pick, plane index), t)
    let cases: [(&str, Pick, usize, f64); 6] = [
        ("x30", x_at(30.0), 1, -1.0),
        ("y0", y_at(0.0), 2, -1.0),
        ("y0", y_at(0.0), 2, 1.0),
        ("chamfer0", c0, 6, 1.0),
        ("chamfer9", c9, 7, 1.0),
        ("x30", x_at(30.0), 1, 1.0),
    ];
    for (name, pick, plane, t) in cases {
        v.push(case(
            &format!("wr657-two-chamfers-shell-{t}-open-{name}"),
            body2(),
            shell_of(&[pick], t),
            Truth::Vol(polytope_shell(&two, &[plane], t)),
        ));
    }

    let three = chamfered_planes(&[e0, e9, e8]);
    let body3 = || chamfered(block(), Edges::Through(vec![mid0, mid9, mid8]), 2.0);
    for d in [1.0, -1.0] {
        v.push(case(
            &format!("wr657-three-chamfers-offset-{d}"),
            body3(),
            Act::SheetOffset { d },
            Truth::Vol(polytope_offset(&three, d)),
        ));
    }
    for (name, pick, plane, t) in [
        ("x30", x_at(30.0), 1, -1.0),
        ("x30", x_at(30.0), 1, 1.0),
        ("chamfer8", c8, 8, 1.0),
    ] {
        v.push(case(
            &format!("wr657-three-chamfers-shell-{t}-open-{name}"),
            body3(),
            shell_of(&[pick], t),
            Truth::Vol(polytope_shell(&three, &[plane], t)),
        ));
    }

    // Every edge: the edges as pairs of the six faces, in the order the planes follow.
    let pairs: Vec<(usize, usize)> = {
        let mut p = Vec::new();
        for i in 0..6 {
            for j in i + 1..6 {
                if i / 2 != j / 2 {
                    p.push((i, j));
                }
            }
        }
        p
    };
    let all = chamfered_planes(&pairs);
    let index_of = |e: (usize, usize)| 6 + pairs.iter().position(|&p| p == e).expect("edge");
    let body_all = || chamfered(block(), Edges::All, 2.0);
    for d in [1.0, -1.0] {
        v.push(case(
            &format!("wr657-all-chamfered-offset-{d}"),
            body_all(),
            Act::SheetOffset { d },
            Truth::Vol(polytope_offset(&all, d)),
        ));
    }
    for (name, pick, plane, t) in [
        ("x30", x_at(30.0), 1, 1.0),
        ("x30", x_at(30.0), 1, -1.0),
        ("z10", z_at(10.0), 5, -1.0),
        ("chamfer0", c0, index_of(e0), 1.0),
        ("chamfer8", c8, index_of(e8), 1.0),
    ] {
        v.push(case(
            &format!("wr657-all-chamfered-shell-{t}-open-{name}"),
            body_all(),
            shell_of(&[pick], t),
            Truth::Vol(polytope_shell(&all, &[plane], t)),
        ));
    }
    // Inset open at a chamfer: the cavity's two walls meet in a line on the chamfer's plane, so
    // the body would touch itself there and a refusal is the truth. The pin builds it
    // (`bug:shell-touching-its-open-face-builds`).
    v.push(case(
        "wr657-all-chamfered-shell--1-open-chamfer0-refused",
        body_all(),
        shell_of(&[c0], -1.0),
        Truth::Refuse,
    ));
}

/// Rounded boxes and discs: `issue_460` (the box, every edge rounded 3, shelled closed) and
/// `wr567_revolution_round_offset_collapses` (a disc r 15 and 5 thick, one rim rounded 1.5,
/// shelled thicker than the round).
fn cases_rounded(v: &mut Vec<Case>) {
    // A box a x b x c with every edge rounded r is the box (a-2r, b-2r, c-2r) grown by r.
    let grown = |a: f64, b: f64, c: f64, r: f64| {
        a * b * c
            + 2.0 * r * (a * b + b * c + a * c)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r * r * r
    };
    v.push(case(
        "issue460-rounded-box-r3-shell-in-2-closed",
        rounded(block(), Edges::All, 3.0),
        shell_of(&[], -2.0),
        Truth::Vol(grown(24.0, 14.0, 4.0, 3.0) - grown(24.0, 14.0, 4.0, 1.0)),
    ));
    // The rim's round removes a corner of area R^2 (1 - pi/4) whose centroid is
    // (10 - 3 pi)/(3 (4 - pi)) R inside the wall (Pappus).
    let (rd, h, r) = (15.0, 5.0, 1.5);
    let corner =
        r * r * (1.0 - PI / 4.0) * 2.0 * PI * (rd - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)));
    let expected = |t: f64| PI * rd * rd * h - corner - PI * (rd - t) * (rd - t) * (h - t);
    for (edge_z, open_z) in [(-h, 0.0), (-h, -h), (0.0, -h)] {
        for t in [1.6, 2.0] {
            v.push(case(
                &format!("wr567-disc-rounded-z{edge_z}-open-z{open_z}-shell-in-{t}"),
                rounded(
                    cyl([0.0, 0.0, -h], rd, h),
                    Edges::Through(vec![[0.0, rd, edge_z]]),
                    r,
                ),
                shell_of(&[z_at(open_z)], -t),
                Truth::Vol(expected(t)),
            ));
        }
    }
}

/// The tail's `solidcore/tests` files that build a body from stated inputs:
/// `issue_1502_thicken_rim_halves` (a half ball shelled each way, open at its flat),
/// `issue_1130_shelled_dome_rim`, `issue_1453_shelled_cylinder_exact_edges` (the frustum) and
/// `issue_865_whole_offset_of_holed_plate`.
fn cases_tail(v: &mut Vec<Case>) {
    let half = |b: Src| ix(ball([0.0; 3], 10.0), b);
    let equator = || half(bx([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]));
    let poles = || half(bx([0.0, -20.0, -20.0], [20.0, 40.0, 40.0]));
    for t in [1.0_f64, -1.0] {
        let (outer, inner): (f64, f64) = if t > 0.0 {
            (10.0 + t, 10.0)
        } else {
            (10.0, 10.0 + t)
        };
        let want = 2.0 / 3.0 * PI * (outer.powi(3) - inner.powi(3));
        v.push(case(
            &format!("issue1502-equator-cap-shell-{t}-open-flat"),
            equator(),
            shell_of(&[z_at(0.0)], t),
            Truth::Vol(want),
        ));
        v.push(case(
            &format!("issue1502-poles-cap-shell-{t}-open-flat"),
            poles(),
            shell_of(&[x_at(0.0)], t),
            Truth::Vol(want),
        ));
    }
    v.push(case(
        "issue1130-dome-r20-shell-in-2-open-flat",
        sub(
            ball([0.0; 3], 20.0),
            bx([-30.0, -30.0, -30.0], [60.0, 60.0, 30.0]),
        ),
        shell_of(&[z_at(0.0)], -2.0),
        Truth::Vol(2.0 / 3.0 * PI * (20.0_f64.powi(3) - 18.0_f64.powi(3))),
    ));
    // The frustum r 5 to r 3 over 10, shelled 1 in open at the top: the cavity is the frustum
    // moved in along its normal (a radius `1 sqrt(1.04)` less) from z = 1 to the top.
    let w = 1.04_f64.sqrt();
    let (r1, r2) = (5.0 - 0.2 - w, 3.0 - w);
    v.push(case(
        "issue1453-frustum-r5-r3-shell-in-1-open-top",
        cone([0.0; 3], 5.0, 3.0, 10.0),
        shell_of(&[z_at(10.0)], -1.0),
        Truth::Vol(frustum(5.0, 3.0, 10.0) - frustum(r1, r2, 9.0)),
    ));
    // The 30 x 20 x 6 plate with a hole r 1.5 at (15, 2.5), the whole body offset in 1.5: the
    // rectangle 27 x 17 over 3, less the hole's offset disc (r 3, centre 1 off the front's
    // offset), less a second hole r 1 at (15, 12) offset to r 2.5 whole.
    let plate = || {
        sub(
            bx([0.0; 3], [30.0, 20.0, 6.0]),
            cyl([15.0, 2.5, -1.0], 1.5, 8.0),
        )
    };
    let (t, r, d) = (1.5_f64, 3.0_f64, 1.0_f64);
    let segment = r * r * (d / r).acos() - d * (r * r - d * d).sqrt();
    let want = ((30.0 - 2.0 * t) * (20.0 - 2.0 * t) - (PI * r * r - segment)) * (6.0 - 2.0 * t);
    v.push(case(
        "issue865-holed-plate-whole-offset-in-1.5",
        plate(),
        Act::SheetOffset { d: -1.5 },
        Truth::Vol(want),
    ));
    v.push(case(
        "issue865-two-holed-plate-whole-offset-in-1.5",
        sub(plate(), cyl([15.0, 12.0, -1.0], 1.0, 8.0)),
        Act::SheetOffset { d: -1.5 },
        Truth::Vol(want - PI * 2.5 * 2.5 * 3.0),
    ));
    cases_round_ended(v);
    cases_two_pins(v);
}

/// #25285 and #25417 (research 80 `PM1-8a-c`, `PF111`): the bottom of the block
/// `[-2, 2]^2 x [0, 1]` moved by `d` past two pins of radius 0.07 hanging to `z = -0.14`
/// about `(1.5, -+y)`: overlapping by exactly the resolution (the pin's corpus case), by less,
/// and touching. The volume is the block's `16 (1 + d)` and the pins' `0.14 - d` of two discs
/// less their lens.
fn cases_two_pins(v: &mut Vec<Case>) {
    const R: f64 = 0.07;
    for (name, y, d) in [
        (
            "issue24992-pins-overlap-1e-5-bottom-out-0.07",
            0.069_995,
            0.07,
        ),
        (
            "issue24992-pins-overlap-2e-6-bottom-out-0.07",
            0.069_999,
            0.07,
        ),
        ("issue25355-pins-touch-bottom-out-0.07", R, 0.07),
        ("issue25355-pins-touch-bottom-in-0.05", R, -0.05),
    ] {
        let lens = 2.0 * R * R * (y / R).acos() - 2.0 * y * (R * R - y * y).sqrt();
        v.push(case(
            name,
            un(
                un(
                    bx([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
                    cyl([1.5, -y, -0.14], R, 0.14),
                ),
                cyl([1.5, y, -0.14], R, 0.14),
            ),
            Act::Move {
                faces: vec![z_at(0.0)],
                d,
            },
            Truth::Vol(16.0 * (1.0 + d) + (0.14 - d) * (2.0 * PI * R * R - lens)),
        ));
    }
    // The side of the pin about `(1.5, -y)` moved by `d`, with the bottom or alone (PF741): off
    // the touch, out of it into the other pin, and across a gap of 0.01.
    let pins = |y: f64| {
        un(
            un(
                bx([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
                cyl([1.5, -y, -0.14], R, 0.14),
            ),
            cyl([1.5, y, -0.14], R, 0.14),
        )
    };
    for (name, y, d, bottom) in [
        (
            "issue25285-touching-pins-bottom-and-side-in",
            R,
            -0.01,
            true,
        ),
        ("issue25285-touching-pins-side-in", R, -0.01, false),
        ("issue25285-touching-pins-side-out", R, 0.01, false),
        ("issue25285-parted-pins-side-out", 0.075, 0.02, false),
    ] {
        let side = Pick::Upright([1.5, -y]);
        let (faces, b) = if bottom {
            (vec![z_at(0.0), side], d)
        } else {
            (vec![side], 0.0)
        };
        let (r1, c) = (R + d, 2.0 * y);
        let lens = if r1 + R > c {
            let a = (c * c + R * R - r1 * r1) / (2.0 * c);
            R * R * (a / R).acos() - a * (R * R - a * a).sqrt() + r1 * r1 * ((c - a) / r1).acos()
                - (c - a) * (R * R - a * a).sqrt()
        } else {
            0.0
        };
        v.push(case(
            name,
            pins(y),
            Act::Move { faces, d },
            Truth::Vol(16.0 * (1.0 + b) + (0.14 - b) * (PI * (R * R + r1 * r1) - lens)),
        ));
    }
    // Three in a row, the middle one's side in.
    v.push(case(
        "issue25285-three-touching-pins-middle-in",
        un(
            un(
                un(
                    bx([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
                    cyl([1.5, -2.0 * R, -0.14], R, 0.14),
                ),
                cyl([1.5, 0.0, -0.14], R, 0.14),
            ),
            cyl([1.5, 2.0 * R, -0.14], R, 0.14),
        ),
        Act::Move {
            faces: vec![Pick::Upright([1.5, 0.0])],
            d: -0.01,
        },
        Truth::Vol(16.0 + 0.14 * PI * (2.0 * R * R + 0.06 * 0.06)),
    ));
}

/// #25614 (research 80 `PM1-8c-d`, `PF119`): a 45 x 25 plate 27.5 tall with its end at
/// `x = 0` rounded by the arc about `(C, 12.5)` of radius `R` (the cylinder cut to
/// `x <= 0`), shelled in open at its side `y = 0` past the wall `R - 12.5` at which the
/// arc's inset still meets the opening. The pin's cavity there: the tube of the wall's
/// radius about the arc's edge on the opening, from the opening to where it touches the
/// inset circle (`y = 12.5 t / R`), then the inset circle and the moved flat walls.
fn cases_round_ended(v: &mut Vec<Case>) {
    const C: f64 = 2.8125;
    const R: f64 = 12.8125;
    let plate = || {
        un(
            bx([0.0; 3], [45.0, 25.0, 27.5]),
            ix(
                cyl([C, 12.5, 0.0], R, 27.5),
                bx([-11.0, 0.0, 0.0], [11.0, 25.0, 27.5]),
            ),
        )
    };
    // The integral of sqrt(a^2 - s^2) from 0 to y.
    let i = |a: f64, y: f64| (y * (a * a - y * y).sqrt() + a * a * (y / a).asin()) / 2.0;
    let section = 45.0 * 25.0 + R * R * (C / R).acos() - C * (R * R - C * C).sqrt();
    for t in [0.375_f64, 1.5] {
        let join = 12.5 * t / R;
        let cavity = (45.0 - t) * join - i(t, join)
            + (25.0 - t - join) * (45.0 - t - C)
            + i(R - t, 12.5 - t)
            - i(R - t, join - 12.5);
        v.push(case(
            &format!("issue25614-round-ended-plate-shell-in-{t}-open-side"),
            plate(),
            shell_of(&[y_at(0.0)], -t),
            Truth::Vol(27.5 * section - (27.5 - 2.0 * t) * cavity),
        ));
    }
}

// ---------------------------------------------------------------------------------------
// The run

fn guarded(f: impl FnOnce() -> Land) -> Land {
    // A panic in either side is a landing, not a failed run.
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(l) => l,
        Err(e) => {
            let w = e
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| e.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default();
            Land::Failed(format!("panic {}", name_of(w.trim_start())))
        }
    }
}

fn line(c: &Case, scx: &Land, pin: &Land) -> String {
    let truth = match c.truth {
        Truth::Vol(_) => "vol",
        Truth::Exact { .. } => "exact",
        Truth::Refuse => "refuse",
    };
    let sampled = match scx {
        Land::Sampled { owed, .. } => format!(" built {owed}"),
        _ => String::new(),
    };
    format!(
        "{} truth={truth} scx={} pin={}{sampled}",
        c.name,
        scx.text(),
        pin.text()
    )
}

/// Runs every case on its own worker (scx, then the pin), as `t_fillets` does, and gives
/// the landings back in case order, so the written lines do not depend on the schedule.
fn run_cases(cs: &[&Case], pins: &Pins) -> Vec<(Land, Land)> {
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicUsize, Ordering};
    let next = AtomicUsize::new(0);
    let rows: Mutex<Vec<Option<(Land, Land)>>> = Mutex::new(cs.iter().map(|_| None).collect());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers.min(cs.len()) {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(c) = cs.get(i) else { break };
                        boundaries::enter("offset", &c.name);
                        let row = (guarded(|| run_scx(c)), pin_land(pins, c));
                        rows.lock().expect("rows")[i] = Some(row);
                    }
                })
                .expect("spawn");
        }
    });
    rows.into_inner()
        .expect("rows")
        .into_iter()
        .map(|r| r.expect("every case ran"))
        .collect()
}

// pin driver: begin
/// The record of the pin's answers (`pin_cache`, 87 QK5), beside the count file, and the
/// sources of its driver.
const PIN_RECORD: &str = "offset_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_offset_replay.rs"];

/// What the pin is given: the body, the act and the truth the landing is judged against.
fn pin_inputs(c: &Case) -> u64 {
    pin_cache::hash(&format!("{:?} {:?} {:?}", c.src, c.act, c.truth))
}

#[cfg(scx_pin_recorder)]
fn enc_land(e: &mut Enc, l: &Land) {
    match l {
        // A sampled build lands and ranks as `Truth` (its owed proof is scx's, not the
        // pin's), so it is recorded as one.
        Land::Truth { contract } | Land::Sampled { contract, .. } => {
            e.w("truth");
            e.u(u64::from(*contract));
        }
        Land::Refused(n) => {
            e.w("refused");
            e.s(n);
        }
        Land::Unsupported(n) => {
            e.w("unsupported");
            e.s(n);
        }
        Land::Differs(x) => {
            e.w("differs");
            e.f(*x);
        }
        Land::Failed(w) => {
            e.w("failed");
            e.s(w);
        }
        Land::Input(w) => {
            e.w("input");
            e.s(w);
        }
    }
}

fn dec_land(d: &mut Dec<'_>) -> Result<Land, String> {
    Ok(match d.w()?.as_str() {
        "truth" => Land::Truth {
            contract: d.u()? != 0,
        },
        "refused" => Land::Refused(d.s()?),
        "unsupported" => Land::Unsupported(d.s()?),
        "differs" => Land::Differs(d.f()?),
        "failed" => Land::Failed(d.s()?),
        "input" => Land::Input(d.s()?),
        w => return Err(format!("`{w}` is not a landing")),
    })
}

#[cfg(scx_pin_recorder)]
fn enc(l: &Land) -> String {
    let mut e = Enc::default();
    enc_land(&mut e, l);
    e.0
}

/// Records the pin's landing on every case (the recorder's `offset`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let all = cases();
    let pins = Pins::open("offset", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &all,
        || {},
        |c| {
            pins.record(
                &c.name,
                pin_inputs(c),
                || guarded(|| pin_side::run_pin(c)),
                enc,
            );
        },
    );
    pins.finish();
}
// pin driver: end

/// The pin's recorded landing on a case.
fn pin_land(pins: &Pins, c: &Case) -> Land {
    pins.answer(&c.name, pin_inputs(c), dec_land)
}

#[test]
fn offset_replay() {
    let all = cases();
    let only = std::env::var("SCX_OFFSET_ONLY").ok();
    let mut out = String::new();
    let mut total = std::collections::BTreeMap::<String, usize>::new();
    let picked: Vec<&Case> = all
        .iter()
        .filter(|c| only.as_ref().is_none_or(|o| c.name.contains(o.as_str())))
        .collect();
    let pins = Pins::open("offset", PIN_RECORD, &PIN_DRIVERS);
    let landed = run_cases(&picked, &pins);
    for (c, (scx, pin)) in picked.iter().zip(landed) {
        let l = line(c, &scx, &pin);
        if only.is_some() {
            eprintln!("{l}");
        }
        for (side, land) in [("scx", &scx), ("pin", &pin)] {
            let head = land.text();
            let head = head.split(':').next().unwrap_or("").to_owned();
            let refuse_ok = matches!(c.truth, Truth::Refuse) && head == "refused";
            *total
                .entry(format!(
                    "{side} {}",
                    if refuse_ok { "refused-as-truth" } else { &head }
                ))
                .or_default() += 1;
        }
        writeln!(out, "{l}").expect("write");
    }
    let mut worse = boundaries::settle("offset");
    if only.is_some() {
        assert!(worse.is_empty(), "{}", worse.join("\n"));
        return;
    }
    let mut summary = String::new();
    for (k, n) in &total {
        writeln!(summary, "# {k} {n}").expect("write");
    }
    let got = format!("{summary}{out}");
    if std::env::var(BLESS).is_ok() {
        super::bless::write(COUNT_FILE, &got);
        return;
    }
    for l in got.lines().filter(|l| !l.starts_with('#')) {
        let name = l.split(' ').next().unwrap_or("");
        let Some(old) = COUNT.lines().find(|o| o.split(' ').next() == Some(name)) else {
            worse.push(format!("new case, bless to record: {l}"));
            continue;
        };
        if old == l {
            continue;
        }
        let scx_of = |s: &str| {
            s.split(' ')
                .find_map(|w| w.strip_prefix("scx="))
                .unwrap_or("")
                .to_owned()
        };
        let refuse = l.contains("truth=refuse");
        let (r_old, r_new) = (
            Land::rank(&scx_of(old), refuse),
            Land::rank(&scx_of(l), refuse),
        );
        if r_new < r_old {
            worse.push(format!("worse: {old}\n   now: {l}"));
        } else if scx_of(old) != scx_of(l) {
            eprintln!("changed (not worse): {l}");
        }
    }
    assert!(worse.is_empty(), "{}", worse.join("\n"));
}
