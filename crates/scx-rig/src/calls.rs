// Written for solidcorex. Apache-2.0.
//! SolidCraft's scx calls as test cases (row PF4309): the `sc-calls` corpus.
//!
//! SolidCraft records every scx call its own tests make and reduces the record to one JSON
//! case per distinct call, `<root>/<area>/<op>-<hash>.json`, with the operand bodies as
//! scx-record body records (`<root>/bodies/<sha256>.scxb`) and STEP texts
//! (`<root>/step/<sha256>.step`), each stored once. This module reads a case ([`load`]),
//! runs it through the scx call its `op` names ([`Op`], scx's own names) under the case's own
//! settings (proofs, budget, seed) and resolution ([`Loaded::call`]), and judges the answer
//! against the case's expectations ([`Loaded::judge`]).
//!
//! A case's JSON:
//!
//! - `op`, `options` (the arguments as values) and `options_debug` (their `Debug` when
//!   captured: each rebuilt argument must print the same, so an argument read wrongly is an
//!   [`InputError`], never a silently different call), `settings` and `resolution`;
//! - `operands`: each a unique `role` and a `file` relative to the root. Roles may share a file;
//! - `expect`: `outcome` `ok` or `refused`; `result_passes_full_check` (the body passes
//!   [`crate::check::verdict`]: clean or warned; a finding kind an operand already fails with
//!   is reported `operand-dirty`, not failed); `verdict_passes` (a check's own findings read
//!   the same way as when captured); `derived` (volume relations to the operands, [`Derived`]);
//!   `every_face_meshed` (a display plan leaves no face unmeshed, row PF4476);
//! - `recorded`: counts, volume, area, triangle or finding counts and the refusal's name. Only
//!   for the changed-report ([`Judged::changed`]): what differs never fails a case.
//!
//! No golden results: a case passes when scx answers as the expectation says, so a result that
//! changes for the better (or equally well) passes too.

use core::fmt;
use std::collections::BTreeMap;
use std::path::Path;

use scx_boolean::{BooleanOp, Membership};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId, VertexId};
use scx_import_sc::Value;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::json::{self, get, num};

/// The scx calls a case may name, by scx's own names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Op {
    /// `scx_boolean::boolean`.
    Boolean,
    /// `scx_boolean::combine` under SolidCraft's rule for a Boolean with a sheet
    /// ([`SheetRule`]).
    CombineSheetRule,
    /// `scx_repair::squeezed_into`.
    SqueezedInto,
    /// `scx_boolean::split` by a sheet tool.
    Split,
    /// `scx_blend::blend_with`.
    BlendWith,
    /// `scx_blend::blend_open`.
    BlendOpen,
    /// `scx_offset::shell`.
    Shell,
    /// `scx_offset::thicken`.
    Thicken,
    /// `scx_offset::offset_faces`.
    OffsetFaces,
    /// `scx_local::move_faces`.
    MoveFaces,
    /// `scx_local::remove_faces`.
    RemoveFaces,
    /// `scx_check::check`.
    Check,
    /// `scx_check::check_edit`.
    CheckEdit,
    /// `scx_mass::mass`.
    Mass,
    /// `scx_tess::display_plan`.
    DisplayPlan,
    /// `scx_tess::plan`.
    Plan,
    /// `scx_tess::tessellate`.
    Tessellate,
    /// `scx_p21::parse`, then `scx_step::import`.
    StepImport,
    /// A rigid draft transform (`Draft::transform`, then `finish`).
    Transform,
}

impl Op {
    /// Every op, in the order above.
    pub const ALL: [Self; 19] = [
        Self::Boolean,
        Self::CombineSheetRule,
        Self::SqueezedInto,
        Self::Split,
        Self::BlendWith,
        Self::BlendOpen,
        Self::Shell,
        Self::Thicken,
        Self::OffsetFaces,
        Self::MoveFaces,
        Self::RemoveFaces,
        Self::Check,
        Self::CheckEdit,
        Self::Mass,
        Self::DisplayPlan,
        Self::Plan,
        Self::Tessellate,
        Self::StepImport,
        Self::Transform,
    ];

    /// The op's name in a case.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Boolean => "boolean",
            Self::CombineSheetRule => "combine_sheet_rule",
            Self::SqueezedInto => "squeezed_into",
            Self::Split => "split",
            Self::BlendWith => "blend_with",
            Self::BlendOpen => "blend_open",
            Self::Shell => "shell",
            Self::Thicken => "thicken",
            Self::OffsetFaces => "offset_faces",
            Self::MoveFaces => "move_faces",
            Self::RemoveFaces => "remove_faces",
            Self::Check => "check",
            Self::CheckEdit => "check_edit",
            Self::Mass => "mass",
            Self::DisplayPlan => "display_plan",
            Self::Plan => "plan",
            Self::Tessellate => "tessellate",
            Self::StepImport => "step_import",
            Self::Transform => "transform",
        }
    }

    /// The op named `name`, if any.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|o| o.name() == name)
    }
}

impl fmt::Display for Op {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A case that cannot be read or rebuilt: a format or mapping fault of the case or of this
/// module, never scx's answer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputError(pub String);

impl fmt::Display for InputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl From<String> for InputError {
    fn from(s: String) -> Self {
        Self(s)
    }
}

impl From<&str> for InputError {
    fn from(s: &str) -> Self {
        Self(s.to_owned())
    }
}

type Read<T> = Result<T, InputError>;

/// Argument fields scx added after a capture, at their default (`<argument>`, `, <field>:
/// <default>`): a capture whose `Debug` lacks the field was made before it and is replayed with
/// the default, which is what SolidCraft's call (taking the rest by default) asks today. In
/// the order added: a capture lacks a field and every one added after it.
const ADDED_SINCE_CAPTURE: &[(&str, &str)] = &[
    ("opts", ", edge_overflow: KeepEdges"),
    ("opts", ", named_fit: Built"),
    ("opts", ", corner: Auto"),
    ("opts", ", corner_at: []"),
    ("opts", ", wall_foot: Stop"),
    ("opts", ", voids: Open"),
    ("opts", ", mixed_patch: Current"),
    // a round saved without the choice ends as every round then did (`SurfaceExtension::saved`)
    ("opts", ", surface_extension: FollowUnlessLevel"),
    (
        "spec",
        ", faces: FaceModes { planar: Shaped, curved: Shaped }",
    ),
    ("opts", ", closed_models: Solids"),
    ("opts", ", mixed_chamfers: FillFirst"),
    ("opts", ", chamfers_meet: Ridge"),
    ("opts", ", small_turns: Bend"),
    ("opts", ", past_side: Fills"),
    ("opts", ", opened: []"),
    ("opts", ", edge_extensions: []"),
    ("opts", ", ends: AsBefore, end_at: []"),
    ("opts", ", net_goal: Approx"),
    ("opts", ", pinched: []"),
    ("opts", ", max_scan_points: None"),
    ("opts", ", tessellated_edges: WiresAndSets"),
    ("opts", ", numbering: File"),
    ("opts", ", net_goal: Approx"),
    ("opts", ", wedges: []"),
    ("opts", ", old_ends: []"),
    ("opts", ", built_on: []"),
    ("opts", ", rim_corner: AsBefore"),
];

/// How a case's replay landed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// Every expectation holds.
    Pass,
    /// An expectation fails: which, and how.
    Fail(String),
    /// The case cannot be read or rebuilt ([`InputError`]).
    Input(String),
}

/// A case's judged answer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Judged {
    /// How it landed.
    pub verdict: Verdict,
    /// What differs from the case's `recorded` values (relative 1e-6), and a changed refusal
    /// name: reported, never failed.
    pub changed: Vec<String>,
}

/// How much of a case [`Loaded::judge`] checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Judge {
    /// The outcome, the result's Full check, the derived relations and the changed-report.
    Full,
    /// The outcome only (for timing the calls).
    OutcomeOnly,
}

/// A refusal or failure read into its kind (`ErrorKind::name`) and name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refusal {
    /// The error's kind: `refused`, `unsupported`, `defect`, `exhausted`, `cancelled`.
    pub kind: &'static str,
    /// The error's stable name, or for an error with no `name` the leading variant names of
    /// its `Debug`.
    pub name: String,
}

/// What a call answered.
#[derive(Debug, Default)]
pub struct Answer {
    /// The body the call made, if it makes one.
    pub body: Option<Brep>,
    /// A check's definite finding kinds (sorted), if the call is a check.
    pub findings: Option<Vec<String>>,
    /// Other observed values by their `recorded` key (for the changed-report).
    pub seen: Vec<(&'static str, f64)>,
    /// A display plan's faces left with no triangles ([`scx_tess::TessPlan::unmeshed`]), by
    /// slot index, if the call is a display plan.
    pub unmeshed: Option<Vec<usize>>,
}

/// A case read, with its operands, document and settings.
#[derive(Debug)]
pub struct Loaded {
    /// The case's name: its path under the root without `.json`.
    pub name: String,
    /// Its op.
    pub op: Op,
    case: Value,
    doc: Document,
    settings: Settings,
    bodies: Vec<(String, Brep)>,
    texts: Vec<(String, String)>,
}

/// One case's replay ([`replay`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Report {
    /// The case's name.
    pub case: String,
    /// Its op's name (empty where the case cannot be read).
    pub op: String,
    /// The judged answer.
    pub judged: Judged,
}

macro_rules! named {
    ($e:expr) => {{
        let e = &$e;
        Refusal {
            kind: e.kind().name(),
            name: e.name().to_owned(),
        }
    }};
}

macro_rules! by_debug_name {
    ($e:expr) => {{
        let e = &$e;
        Refusal {
            kind: e.kind().name(),
            name: debug_name(e),
        }
    }};
}

/// The first three variant-like words of `e`'s `Debug` (capitalised, not an id or a value
/// type), joined by `/`: the name of an error that has no stable `name`.
fn debug_name(e: &dyn fmt::Debug) -> String {
    let text = format!("{e:?}");
    text.split(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .filter(|t| {
            t.chars().next().is_some_and(|c| c.is_ascii_uppercase())
                && !t.ends_with("Id")
                && !matches!(*t, "Some" | "None" | "Length" | "Point3" | "Vec3")
        })
        .take(3)
        .collect::<Vec<_>>()
        .join("/")
}

fn f(v: &Value, what: &str) -> Read<f64> {
    num(v).ok_or_else(|| format!("{what}: not a number").into())
}

fn word<'a>(v: &'a Value, what: &str) -> Read<&'a str> {
    v.as_str()
        .ok_or_else(|| format!("{what}: not a word").into())
}

fn id(v: &Value, what: &str) -> Read<u32> {
    match v {
        Value::Unsigned(u) => u32::try_from(*u).map_err(|_| format!("{what}: not an id").into()),
        _ => Err(format!("{what}: not an id").into()),
    }
}

/// A whole number written as an integer: read exactly (a seed passes 2^53).
fn whole(v: &Value, what: &str) -> Read<Option<u64>> {
    match v {
        Value::Null => Ok(None),
        Value::Unsigned(u) => Ok(Some(*u)),
        _ => Err(format!("{what}: not a whole number").into()),
    }
}

fn xyz(v: &Value, what: &str) -> Read<[f64; 3]> {
    match json::nums(v).as_deref() {
        Some(&[x, y, z]) => Ok([x, y, z]),
        _ => Err(format!("{what}: not three numbers").into()),
    }
}

fn point(v: &Value, what: &str) -> Read<Point3> {
    let [x, y, z] = xyz(v, what)?;
    Ok(Point3::new(x, y, z))
}

fn vector(v: &Value, what: &str) -> Read<Vec3> {
    let [x, y, z] = xyz(v, what)?;
    Ok(Vec3::new(x, y, z))
}

fn unit(v: &Value, what: &str) -> Read<UnitVec3> {
    vector(v, what)?
        .normalized()
        .ok_or_else(|| format!("{what}: zero").into())
}

fn mm(v: &Value, what: &str) -> Read<Length> {
    f(v, what).map(Length::from_mm)
}

fn two(v: &Value, what: &str) -> Read<(f64, f64)> {
    match json::nums(v).as_deref() {
        Some(&[a, b]) => Ok((a, b)),
        _ => Err(format!("{what}: not two numbers").into()),
    }
}

/// What a move does at a plate, by the name of the choice. A call taken before there was one holds that.
fn at_plate(v: &Value) -> Read<scx_local::AtPlate> {
    if is_null(v) {
        return Ok(scx_local::AtPlate::AsBefore);
    }
    v.as_str()
        .and_then(scx_local::AtPlate::from_code)
        .ok_or_else(|| format!("at_plate: {v:?}").into())
}

/// What a moved face does past the end of one beside it, by the name of the choice. A call taken before there
/// was one holds that.
fn past_end(v: &Value) -> Read<scx_local::PastEnd> {
    if is_null(v) {
        return Ok(scx_local::PastEnd::AsBefore);
    }
    v.as_str()
        .and_then(|code| scx_local::PastEnd::from_code(Some(code)))
        .ok_or_else(|| format!("past_end: {v:?}").into())
}

/// What becomes of a chamfer beside a moved face, by the name of the choice. A call taken before there was one holds
/// that.
fn chamfers(v: &Value) -> Read<scx_local::MovedChamfers> {
    let code = if is_null(v) {
        None
    } else {
        Some(v.as_str().ok_or_else(|| format!("chamfers: {v:?}"))?)
    };
    scx_local::MovedChamfers::from_code(code).ok_or_else(|| format!("chamfers: {v:?}").into())
}

fn is_null(v: &Value) -> bool {
    matches!(v, Value::Null)
}

fn faces(v: &Value) -> Read<Vec<FaceId>> {
    v.as_array()
        .ok_or("faces: not a list")?
        .iter()
        .map(|x| id(x, "face").map(FaceId::from_raw))
        .collect()
}

/// The value among `all` whose `Debug` is `w`.
fn by_debug<T: fmt::Debug + Copy>(w: &str, all: &[T], what: &str) -> Read<T> {
    all.iter()
        .copied()
        .find(|v| format!("{v:?}") == w)
        .ok_or_else(|| format!("{what}: no value {w}").into())
}

fn body_answer(body: Brep) -> Answer {
    Answer {
        body: Some(body),
        ..Answer::default()
    }
}

#[allow(clippy::cast_precision_loss)]
fn count(n: usize) -> f64 {
    n as f64
}

fn findings_answer(found: &scx_check::Findings) -> Answer {
    let mut kinds = match crate::check::read(found) {
        crate::check::Verdict::Fails(k) => k,
        _ => Vec::new(),
    };
    kinds.sort();
    Answer {
        findings: Some(kinds),
        seen: vec![("findings", count(found.list.len()))],
        ..Answer::default()
    }
}

/// SolidCraft's rule for a Boolean with a sheet operand (its `sheet_rule`): by the Boolean's
/// op and which operands are sheets, which cells are solid and which faces between cells are
/// kept, for `scx_boolean::combine`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SheetRule {
    /// The Boolean.
    pub op: BooleanOp,
    /// Whether operand `a` is a sheet.
    pub sheet_a: bool,
    /// Whether operand `b` is a sheet.
    pub sheet_b: bool,
}

impl SheetRule {
    /// The solid operand's index, when only one operand is a sheet: its cells decide.
    const fn solid_index(self) -> usize {
        if self.sheet_a { 1 } else { 0 }
    }

    /// Whether a cell of membership `m` is solid in the result.
    #[must_use]
    pub fn solid(self, m: Membership) -> bool {
        if self.sheet_a && self.sheet_b {
            return false;
        }
        let s = self.solid_index();
        match self.op {
            BooleanOp::Union => m.contains(s),
            BooleanOp::Subtract => !self.sheet_a && m.contains(s),
            BooleanOp::Intersect => false,
        }
    }

    /// Whether a face between cells of memberships `m` and `o` is kept.
    #[must_use]
    pub fn face(self, m: Membership, o: Membership) -> bool {
        if self.sheet_a && self.sheet_b {
            return matches!(self.op, BooleanOp::Union) || m == o;
        }
        let s = self.solid_index();
        let inside = m.contains(s) && o.contains(s);
        let outside = !m.contains(s) && !o.contains(s);
        match self.op {
            BooleanOp::Union => outside,
            BooleanOp::Subtract if self.sheet_a => outside,
            BooleanOp::Intersect | BooleanOp::Subtract => inside,
        }
    }
}

fn boolean_op(o: &Value) -> Read<BooleanOp> {
    by_debug(
        word(get(o, "op"), "op")?,
        &[BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect],
        "op",
    )
}

fn scope(o: &Value) -> Read<scx_check::Scope> {
    use scx_check::Scope;
    by_debug(
        word(get(o, "scope"), "scope")?,
        &[Scope::Import, Scope::Stitched, Scope::Full, Scope::Feature],
        "scope",
    )
}

fn join(o: &Value) -> Read<scx_offset::Join> {
    use scx_offset::Join;
    by_debug(
        word(get(o, "join"), "join")?,
        &[Join::Extend, Join::Round],
        "join",
    )
}

impl Loaded {
    /// The rebuilt argument `key` must print as the capture did (`options_debug`), where the
    /// capture wrote it.
    fn same_debug(&self, key: &str, rebuilt: &dyn fmt::Debug) -> Read<()> {
        let head = format!("{key}: ");
        let want = get(&self.case, "options_debug").as_array().and_then(|a| {
            a.iter()
                .filter_map(Value::as_str)
                .find(|s| s.starts_with(&head))
        });
        let Some(want) = want else {
            return Ok(());
        };
        let got = format!("{head}{rebuilt:?}");
        // a capture made before the fields added from the `i`th on (in the order added)
        let added: Vec<&str> = ADDED_SINCE_CAPTURE
            .iter()
            .filter(|(k, _)| *k == key)
            .map(|(_, field)| *field)
            .collect();
        let older = |i: usize| {
            added
                .get(i..)
                .unwrap_or_default()
                .iter()
                .fold(got.clone(), |t, field| t.replacen(field, "", 1))
        };
        if (0..=added.len()).any(|i| older(i) == want) {
            Ok(())
        } else {
            Err(format!("{key} rebuilds otherwise: captured `{want}`, rebuilt `{got}`").into())
        }
    }

    fn body(&self, role: &str) -> Read<&Brep> {
        self.bodies
            .iter()
            .find(|(r, _)| r == role)
            .map(|(_, b)| b)
            .ok_or_else(|| format!("no body operand {role}").into())
    }

    fn text(&self, role: &str) -> Read<&str> {
        self.texts
            .iter()
            .find(|(r, _)| r == role)
            .map(|(_, t)| t.as_str())
            .ok_or_else(|| format!("no text operand {role}").into())
    }

    fn tess_spec(&self, o: &Value) -> Read<scx_tess::TessSpec> {
        let s = get(o, "spec");
        let res = Resolution::new(mm(get(s, "resolution"), "spec resolution")?)
            .ok_or("spec resolution: not a resolution")?;
        let e = |e: scx_tess::TessError| InputError(format!("spec: {e}"));
        let mut spec = scx_tess::TessSpec::new(mm(get(s, "chord"), "chord")?, res).map_err(e)?;
        if let Some(a) = num(get(s, "angle")) {
            spec = spec.with_angle(a).map_err(e)?;
        }
        if let Some(a) = num(get(s, "angle_floor")) {
            spec = spec.with_angle_floor(Length::from_mm(a)).map_err(e)?;
        }
        if let Some(a) = num(get(s, "edge_length")) {
            spec = spec.with_edge_length(Length::from_mm(a)).map_err(e)?;
        }
        if let Some(a) = num(get(s, "min_angle")) {
            spec = spec.with_min_angle(a).map_err(e)?;
        }
        self.same_debug("spec", &spec)?;
        Ok(spec)
    }

    fn blend_args(&self, o: &Value) -> Read<(Vec<scx_blend::BlendAsk>, scx_blend::BlendOptions)> {
        use scx_blend::{
            BlendAsk, BlendOptions, Chamfer, ChamferCorner, ChamfersMeet, EdgeOverflow, EdgeTurn,
            EndAt, EndStyle, MixedChamfers, Order2Fill, RimCorner, SetBack, Size, TakenWhole,
            TurnChoice,
        };
        use scx_surface::blend::{NetFit, Rho, Section};
        let mut asks = Vec::new();
        for a in get(o, "asks").as_array().ok_or("asks: not a list")? {
            let edges = get(a, "edges")
                .as_array()
                .ok_or("ask edges: not a list")?
                .iter()
                .map(|x| id(x, "edge").map(EdgeId::from_raw))
                .collect::<Read<Vec<_>>>()?;
            let s = get(a, "size");
            let size = if let Some(r) = num(get(s, "radius")) {
                Size::Radius(Length::from_mm(r))
            } else if let Some(w) = num(get(s, "chord_width")) {
                Size::ChordWidth(Length::from_mm(w))
            } else if let Some(d) = num(get(s, "chamfer")) {
                Size::Chamfer(Chamfer::Equal(Length::from_mm(d)))
            } else if !is_null(get(s, "chamfer_distances")) {
                let (first, second) = two(get(s, "chamfer_distances"), "chamfer_distances")?;
                Size::Chamfer(Chamfer::Distances {
                    first: Length::from_mm(first),
                    second: Length::from_mm(second),
                    along: FaceId::from_raw(id(get(s, "along"), "along")?),
                })
            } else {
                return Err("ask size: none read".into());
            };
            let sec = get(a, "section");
            let section = match sec.as_str() {
                Some("chord") => Section::Chord,
                Some("circle") => Section::Circle,
                Some(other) => return Err(format!("section: no value {other}").into()),
                None => Section::Conic(
                    Rho::new(f(get(sec, "conic"), "conic")?).map_err(|e| format!("rho: {e}"))?,
                ),
            };
            asks.push(BlendAsk {
                edges,
                size,
                section,
            });
        }
        let p = get(o, "opts");
        let mut opts = BlendOptions {
            surface_extension: scx_blend::SurfaceExtension::saved(None),
            ..BlendOptions::default()
        };
        // a record names no surface extension: it reads as a round saved without one
        for s in get(p, "setbacks")
            .as_array()
            .ok_or("setbacks: not a list")?
        {
            let vertex = match get(s, "vertex") {
                Value::Null => None,
                v => Some(VertexId::from_raw(id(v, "vertex")?)),
            };
            opts.setbacks.push(SetBack {
                edge: EdgeId::from_raw(id(get(s, "edge"), "edge")?),
                vertex,
                distance: mm(get(s, "distance"), "distance")?,
            });
        }
        let fit = get(p, "fit");
        opts.fit = if fit.as_str() == Some("exact") {
            NetFit::Exact
        } else if let Some(bound) = num(get(fit, "reduce")) {
            NetFit::Reduce { bound }
        } else {
            NetFit::Taper {
                bound: f(get(fit, "taper"), "taper")?,
            }
        };
        opts.chamfer_corner = by_debug(
            word(get(p, "chamfer_corner"), "chamfer_corner")?,
            &[ChamferCorner::Mitre, ChamferCorner::Facet],
            "chamfer_corner",
        )?;
        // a call recorded before the choice (row PF7424) has no such option: the default
        if !is_null(get(p, "mixed_chamfers")) {
            opts.mixed_chamfers = by_debug(
                word(get(p, "mixed_chamfers"), "mixed_chamfers")?,
                &[MixedChamfers::FillFirst, MixedChamfers::Flat],
                "mixed_chamfers",
            )?;
        }
        // a call recorded before the choice (row PF13349) has no such option: the default
        if !is_null(get(p, "rim_corner")) {
            opts.rim_corner = by_debug(
                word(get(p, "rim_corner"), "rim_corner")?,
                &[RimCorner::AsBefore, RimCorner::Ball],
                "rim_corner",
            )?;
        }
        // a call recorded before the choice (row PF8849) has no such option: the default
        if !is_null(get(p, "chamfers_meet")) {
            opts.chamfers_meet = by_debug(
                word(get(p, "chamfers_meet"), "chamfers_meet")?,
                &[ChamfersMeet::Ridge, ChamfersMeet::OnePlane],
                "chamfers_meet",
            )?;
        }
        let turns = [
            TurnChoice::Mitre,
            TurnChoice::Swept,
            TurnChoice::Auto,
            TurnChoice::MitreFirst,
        ];
        opts.turn = by_debug(word(get(p, "turn"), "turn")?, &turns, "turn")?;
        for t in get(p, "edge_turns")
            .as_array()
            .ok_or("edge_turns: not a list")?
        {
            let mut et = EdgeTurn::new(
                EdgeId::from_raw(id(get(t, "edge"), "edge")?),
                by_debug(word(get(t, "turn"), "turn")?, &turns, "turn")?,
                id(get(t, "group"), "group")?,
            );
            if !is_null(get(t, "vertex")) {
                et.vertex = Some(VertexId::from_raw(id(get(t, "vertex"), "vertex")?));
            }
            opts.edge_turns.push(et);
        }
        opts.order2_fill = by_debug(
            word(get(p, "order2_fill"), "order2_fill")?,
            &[Order2Fill::Planar, Order2Fill::MinimumVariation],
            "order2_fill",
        )?;
        opts.taken_whole = by_debug(
            word(get(p, "taken_whole"), "taken_whole")?,
            &[TakenWhole::Carry, TakenWhole::Drop],
            "taken_whole",
        )?;
        if !is_null(get(p, "edge_overflow")) {
            opts.edge_overflow = by_debug(
                word(get(p, "edge_overflow"), "edge_overflow")?,
                &[EdgeOverflow::KeepEdges, EdgeOverflow::RollPast],
                "edge_overflow",
            )?;
        }
        self.same_debug("asks", &asks)?;
        let style = |v: &Value| {
            by_debug(
                word(v, "ends")?,
                &[EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn],
                "ends",
            )
        };
        // a call captured before a blend's ends had a style (row PF7967) states none: the rule it was
        // built by, which is the default
        if !is_null(get(p, "ends")) {
            opts.ends = style(get(p, "ends"))?;
        }
        for x in get(p, "end_at").as_array().unwrap_or_default() {
            opts.end_at.push(EndAt {
                edge: EdgeId::from_raw(id(get(x, "edge"), "edge")?),
                vertex: VertexId::from_raw(id(get(x, "vertex"), "vertex")?),
                style: style(get(x, "style"))?,
            });
        }
        self.same_debug("opts", &opts)?;
        Ok((asks, opts))
    }

    fn thicken_how(&self, h: &Value) -> Read<scx_offset::Thicken> {
        use scx_offset::Thicken;
        let how = if let Some(x) = num(get(h, "out")) {
            Thicken::Out(Length::from_mm(x))
        } else if let Some(x) = num(get(h, "in")) {
            Thicken::In(Length::from_mm(x))
        } else if !is_null(get(h, "both")) {
            let (out, inside) = two(get(h, "both"), "both")?;
            Thicken::Both {
                out: Length::from_mm(out),
                inside: Length::from_mm(inside),
            }
        } else {
            Thicken::Toward {
                point: point(get(h, "toward"), "toward")?,
                thickness: mm(get(h, "thickness"), "thickness")?,
            }
        };
        self.same_debug("how", &how)?;
        Ok(how)
    }

    fn motion(&self, m: &Value) -> Read<scx_local::Motion> {
        use scx_local::Motion;
        let by = if !is_null(get(m, "translate")) {
            Motion::Translate(vector(get(m, "translate"), "translate")?)
        } else if let Some(x) = num(get(m, "offset")) {
            Motion::Offset(Length::from_mm(x))
        } else if !is_null(get(m, "rotate")) {
            let r = get(m, "rotate");
            Motion::Rotate {
                point: point(get(r, "point"), "point")?,
                axis: unit(get(r, "axis"), "axis")?,
                angle: f(get(r, "angle"), "angle")?,
            }
        } else {
            let r = get(m, "turn_then_shift");
            Motion::TurnThenShift {
                point: point(get(r, "point"), "point")?,
                axis: unit(get(r, "axis"), "axis")?,
                angle: f(get(r, "angle"), "angle")?,
                shift: vector(get(r, "shift"), "shift")?,
            }
        };
        self.same_debug("motion", &by)?;
        Ok(by)
    }

    fn mass_spec(&self, o: &Value) -> Read<scx_mass::MassSpec> {
        let acc = scx_mass::RelAccuracy::new(f(get(o, "accuracy"), "accuracy")?)
            .map_err(|e| format!("accuracy: {e}"))?;
        let mut spec = scx_mass::MassSpec::new(acc);
        spec.density = f(get(o, "density"), "density")?;
        if !is_null(get(o, "about")) {
            spec.about = Some(point(get(o, "about"), "about")?);
        }
        self.same_debug("spec", &spec)?;
        Ok(spec)
    }

    fn read_options(&self, p: &Value) -> Read<scx_step::ReadOptions> {
        let mut opts = scx_step::ReadOptions::default();
        if !is_null(get(p, "assume_units")) {
            opts = opts.assuming_units(scx_p21::units::Units::default());
        }
        if get(p, "close_gaps").as_bool() == Some(true) {
            opts = opts.closing_gaps();
        }
        if get(p, "surfaces_of_refused").as_bool() == Some(true) {
            opts = opts.keeping_refused_as_surfaces();
        }
        if get(p, "proved_to").as_str() == Some("Source") {
            opts = opts.proving_to(scx_step::ProvedTo::Source);
        }
        if get(p, "heal").as_bool() == Some(true) {
            opts = opts.healing();
        }
        self.same_debug("opts", &opts)?;
        Ok(opts)
    }

    fn affine(o: &Value) -> Read<scx_num::math::Affine> {
        let rows = get(o, "matrix").as_array().ok_or("matrix: not rows")?;
        let mut m = [[0.0; 4]; 4];
        if rows.len() != 4 {
            return Err("matrix: not four rows".into());
        }
        for (row, r) in m.iter_mut().zip(rows) {
            match json::nums(r) {
                Some(r) if r.len() == 4 => row.copy_from_slice(&r),
                _ => return Err("matrix row: not four numbers".into()),
            }
        }
        let [c0, c1, c2, c3] = m;
        let col = |c: [f64; 4]| Vec3::new(c[0], c[1], c[2]);
        Ok(scx_num::math::Affine::from_axes(
            col(c0),
            col(c1),
            col(c2),
            Point3::new(c3[0], c3[1], c3[2]),
        ))
    }

    /// Runs the case's call under its own settings and document: the call's answer, or its
    /// refusal or failure.
    ///
    /// # Errors
    ///
    /// [`InputError`] where an argument cannot be read or rebuilds otherwise than captured.
    pub fn call(&self) -> Read<Result<Answer, Refusal>> {
        let o = get(&self.case, "options");
        let stop = Stop::new();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&self.doc, &self.settings, &mut scratch, &stop, &NoTrace);
        let budget = || Budget::new(self.settings.budget);
        Ok(match self.op {
            Op::Boolean => {
                let op = boolean_op(o)?;
                scx_boolean::boolean(self.body("a")?, self.body("b")?, op, &mut cx)
                    .map(|d| body_answer(d.body))
                    .map_err(|e| named!(e))
            }
            Op::CombineSheetRule => {
                let rule = SheetRule {
                    op: boolean_op(o)?,
                    sheet_a: get(o, "sheet_a").as_bool().ok_or("sheet_a: not a bool")?,
                    sheet_b: get(o, "sheet_b").as_bool().ok_or("sheet_b: not a bool")?,
                };
                let solid = move |m| rule.solid(m);
                let face = move |m, o| rule.face(m, o);
                let rule = scx_boolean::Rule {
                    solid: &solid,
                    faces: scx_boolean::Faces::Where(&face),
                };
                scx_boolean::combine(self.body("a")?, self.body("b")?, &rule, &mut cx)
                    .map(|d| body_answer(d.body))
                    .map_err(|e| named!(e))
            }
            Op::SqueezedInto => {
                scx_repair::squeezed_into(self.body("body")?, self.body("into")?, &mut cx)
                    .map(|d| body_answer(d.body))
                    .map_err(|e| named!(e))
            }
            Op::Split => {
                let tool = scx_boolean::Tool::Sheet {
                    sheet: self.body("sheet")?,
                    facing: FaceId::from_raw(id(get(o, "facing"), "facing")?),
                };
                scx_boolean::split(self.body("body")?, &tool, &mut cx)
                    .map(|s| body_answer(s.done.body))
                    .map_err(|e| named!(e))
            }
            Op::BlendWith => {
                let (asks, opts) = self.blend_args(o)?;
                scx_blend::blend_with(self.body("body")?, &asks, &opts, &mut cx)
                    .map(|d| body_answer(d.done.body))
                    .map_err(|e| named!(e))
            }
            Op::BlendOpen => {
                let (asks, opts) = self.blend_args(o)?;
                scx_blend::blend_open(self.body("body")?, &asks, &opts, &mut cx)
                    .map(|d| body_answer(d.done.body))
                    .map_err(|e| by_debug_name!(e))
            }
            Op::Shell => scx_offset::shell(
                self.body("body")?,
                &faces(get(o, "open"))?,
                mm(get(o, "thickness"), "thickness")?,
                join(o)?,
                &mut cx,
            )
            .map(|d| body_answer(d.body))
            .map_err(|e| by_debug_name!(e)),
            Op::Thicken => {
                let how = self.thicken_how(get(o, "how"))?;
                scx_offset::thicken(self.body("body")?, how, join(o)?, &mut cx)
                    .map(|d| body_answer(d.body))
                    .map_err(|e| by_debug_name!(e))
            }
            Op::OffsetFaces => {
                let mut asks = Vec::new();
                for a in get(o, "asks").as_array().ok_or("asks: not a list")? {
                    let [fv, dv] = a.as_array().unwrap_or_default() else {
                        return Err("ask: not a pair".into());
                    };
                    asks.push((FaceId::from_raw(id(fv, "face")?), mm(dv, "distance")?));
                }
                let past = scx_local::MoveOptions::as_saved()
                    .past_end(past_end(get(o, "past_end"))?)
                    .chamfers(chamfers(get(o, "chamfers"))?);
                scx_offset::offset_faces_with(self.body("body")?, &asks, join(o)?, past, &mut cx)
                    .map(|d| body_answer(d.body))
                    .map_err(|e| by_debug_name!(e))
            }
            Op::MoveFaces => {
                let by = self.motion(get(o, "motion"))?;
                let how = scx_local::MoveOptions::from(at_plate(get(o, "at_plate"))?)
                    .past_end(past_end(get(o, "past_end"))?)
                    .chamfers(chamfers(get(o, "chamfers"))?);
                let picks = faces(get(o, "faces"))?;
                scx_local::move_faces_with(self.body("body")?, &picks, by, how, &mut cx)
                    .map(|d| body_answer(d.body))
                    .map_err(|e| by_debug_name!(e))
            }
            Op::RemoveFaces => {
                scx_local::remove_faces(self.body("body")?, &faces(get(o, "faces"))?, &mut cx)
                    .map(|d| body_answer(d.done.body))
                    .map_err(|e| by_debug_name!(e))
            }
            Op::Check => scx_check::check(self.body("body")?, &mut cx, scope(o)?)
                .map(|f| findings_answer(&f))
                .map_err(|e| named!(e)),
            Op::CheckEdit => scx_check::check_edit(
                self.body("body")?,
                self.body("base")?,
                None,
                &mut cx,
                scope(o)?,
            )
            .map(|f| findings_answer(&f))
            .map_err(|e| named!(e)),
            Op::Mass => {
                let spec = self.mass_spec(o)?;
                let mut scratch = Scratch::new();
                scx_mass::mass(
                    self.body("body")?,
                    &spec,
                    &mut scratch,
                    &mut budget(),
                    &stop,
                )
                .map(|m| Answer {
                    seen: vec![("volume", m.volume), ("area", m.area)],
                    ..Answer::default()
                })
                .map_err(|e| named!(e))
            }
            Op::DisplayPlan | Op::Plan | Op::Tessellate => {
                let spec = self.tess_spec(o)?;
                let body = self.body("body")?;
                let triangles = match self.op {
                    Op::DisplayPlan => scx_tess::display_plan(
                        body,
                        &spec,
                        self.settings.proofs,
                        &mut budget(),
                        &stop,
                    )
                    .map(|(p, _)| {
                        let unmeshed = p.unmeshed.iter().map(|u| u.face.index()).collect();
                        (p.mesh.triangles.len(), Some(unmeshed))
                    }),
                    Op::Plan => scx_tess::plan(body, &spec, &mut budget(), &stop)
                        .map(|(m, _)| (m.triangles.len(), None)),
                    _ => scx_tess::tessellate(body, &spec, &mut budget(), &stop)
                        .map(|m| (m.triangles.len(), None)),
                };
                triangles
                    .map(|(n, unmeshed)| Answer {
                        seen: vec![("triangles", count(n))],
                        unmeshed,
                        ..Answer::default()
                    })
                    .map_err(|e| named!(e))
            }
            Op::StepImport => {
                let opts = self.read_options(get(o, "opts"))?;
                let parsed = scx_p21::parse(self.text("text")?)
                    .map_err(|e| InputError(format!("p21: {e}")))?;
                scx_step::import(&parsed.exchange, &opts, &mut cx)
                    .map(|imp| {
                        let faces: usize = imp.built.iter().map(|b| b.body.faces().count()).sum();
                        Answer {
                            seen: vec![
                                ("built", count(imp.built.len())),
                                ("unbuilt", count(imp.unbuilt.len())),
                                ("faces", count(faces)),
                            ],
                            ..Answer::default()
                        }
                    })
                    .map_err(|e| named!(e))
            }
            Op::Transform => {
                let a = Self::affine(o)?;
                let mut draft = self.body("body")?.edit();
                match draft.transform(&a, &self.doc) {
                    Err(e) => Err(by_debug_name!(e)),
                    Ok(()) => draft
                        .finish(&self.doc)
                        .map(|(b, _)| body_answer(b))
                        .map_err(|e| named!(e)),
                }
            }
        })
    }

    /// `answered` judged against the case's expectations (as much as `how` asks), with what
    /// differs from the recorded values.
    #[must_use]
    pub fn judge(&self, answered: Result<Answer, Refusal>, how: Judge) -> Judged {
        let mut changed = Vec::new();
        let expect = get(&self.case, "expect");
        let recorded = get(&self.case, "recorded");
        let want = get(expect, "outcome").as_str().unwrap_or("ok");
        let ans = match (answered, want) {
            (Ok(a), "ok") => a,
            (Err(r), "refused") if r.kind == "refused" => {
                let was = get(recorded, "name").as_str().unwrap_or("?");
                if was != r.name {
                    changed.push(format!("refusal name {was} -> {}", r.name));
                }
                return Judged {
                    verdict: Verdict::Pass,
                    changed,
                };
            }
            (Ok(a), _) => {
                // Say whether what it builds now is a valid body (a refusal that became a
                // build may be a gain; the case still fails until it is re-captured).
                let mut body = Vec::new();
                if let Some(b) = &a.body {
                    self.full_check(b, &mut body, &mut changed);
                }
                let was = get(recorded, "name").as_str().unwrap_or("?");
                let check = match (&a.body, body.as_slice()) {
                    (None, _) => String::new(),
                    (Some(_), []) => ", its body passes the Full check".to_owned(),
                    (Some(_), f) => format!(", its body fails: {}", f.join("; ")),
                };
                return Judged {
                    verdict: Verdict::Fail(format!("builds where it {want} ({was}){check}")),
                    changed,
                };
            }
            (Err(r), _) => {
                return Judged {
                    verdict: Verdict::Fail(format!("{} {}", r.kind, r.name)),
                    changed,
                };
            }
        };
        if how == Judge::OutcomeOnly {
            return Judged {
                verdict: Verdict::Pass,
                changed,
            };
        }
        let mut fails = Vec::new();
        if let Some(body) = &ans.body {
            if get(expect, "result_passes_full_check").as_bool() == Some(true) {
                self.full_check(body, &mut fails, &mut changed);
            }
            for rel in get(expect, "derived").as_array().into_iter().flatten() {
                let checked = match rel.as_str().and_then(Derived::named) {
                    Some(d) => self.derived(d, body),
                    None => Err(format!("derived {rel:?}: not known")),
                };
                if let Err(e) = checked {
                    fails.push(e);
                }
            }
            changed_from(recorded, "faces", count(body.faces().count()), &mut changed);
            changed_from(recorded, "edges", count(body.edges().count()), &mut changed);
            changed_from(
                recorded,
                "vertices",
                count(body.vertices().count()),
                &mut changed,
            );
            if let Some(m) = mass_of(body) {
                changed_from(recorded, "volume", m.volume, &mut changed);
                changed_from(recorded, "area", m.area, &mut changed);
            }
        }
        if let (Some(want), Some(kinds)) = (get(expect, "verdict_passes").as_bool(), &ans.findings)
            && kinds.is_empty() != want
        {
            fails.push(format!(
                "check verdict passes {}, captured {want}: {kinds:?}",
                kinds.is_empty()
            ));
        }
        if get(expect, "every_face_meshed").as_bool() == Some(true)
            && let Some(faces) = ans.unmeshed.as_ref().filter(|f| !f.is_empty())
        {
            fails.push(format!("faces left unmeshed: {faces:?}"));
        }
        for &(k, v) in &ans.seen {
            changed_from(recorded, k, v, &mut changed);
        }
        Judged {
            verdict: if fails.is_empty() {
                Verdict::Pass
            } else {
                Verdict::Fail(fails.join("; "))
            },
            changed,
        }
    }

    /// The Full check of `body` by SolidCraft's rule ([`crate::check::verdict`]): what fails
    /// goes to `fails`. A finding kind an operand already fails with is the operand's, not the
    /// call's: it goes to `changed` as `operand-dirty` (the operands are checked only when the
    /// result fails, so a clean result costs nothing more).
    fn full_check(&self, body: &Brep, fails: &mut Vec<String>, changed: &mut Vec<String>) {
        let verdict = |b: &Brep| {
            let stop = Stop::new();
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&self.doc, &self.settings, &mut scratch, &stop, &NoTrace);
            crate::check::verdict(b, &mut cx)
        };
        let kinds = match verdict(body) {
            Ok(v) if v.passes() => return,
            Ok(crate::check::Verdict::Fails(k)) => k,
            Ok(v) => return fails.push(format!("full check: {v:?}")),
            Err(e) => return fails.push(format!("full check: {e:?}")),
        };
        let mut dirty: Vec<String> = Vec::new();
        for (_, b) in &self.bodies {
            if let Ok(crate::check::Verdict::Fails(k)) = verdict(b) {
                dirty.extend(k);
            }
        }
        let (excused, own): (Vec<String>, Vec<String>) =
            kinds.into_iter().partition(|k| dirty.contains(k));
        if !excused.is_empty() {
            changed.push(format!("operand-dirty: {excused:?}"));
        }
        if !own.is_empty() {
            fails.push(format!("full check: Fails({own:?})"));
        }
    }

    /// Checks the relation `rel` of the result `out` to the operands; `Err` names the miss.
    fn derived(&self, rel: Derived, out: &Brep) -> Result<(), String> {
        let v = |b: &Brep| {
            mass_of(b)
                .map(|m| m.volume)
                .ok_or_else(|| "no volume".to_owned())
        };
        let operand = |role| self.body(role).map_err(|e| e.0);
        let r = v(out)?;
        let (a, b) = match rel {
            Derived::VolumeEqualsOperand => (v(operand("body")?)?, 0.0),
            _ => (v(operand("a")?)?, v(operand("b")?)?),
        };
        // The mass's own accuracy (1e-9 relative) widened to 1e-6 of the largest volume, for
        // the operands' resolution.
        let tol = 1e-6 * a.abs().max(b.abs()).max(r.abs()).max(1e-12);
        let holds = match rel {
            Derived::VolumeEqualsOperand => (r - a).abs() <= tol,
            Derived::UnionBetweenMaxAndSum => r >= a.max(b) - tol && r <= a + b + tol,
            Derived::SubtractAtMostA => r <= a + tol,
            Derived::IntersectAtMostMin => r <= a.min(b) + tol,
        };
        if holds {
            Ok(())
        } else {
            Err(format!("{}: result {r}, operands {a} {b}", rel.name()))
        }
    }
}

/// A relation of a result's volume to its operands', derived when the case was reduced.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Derived {
    /// Union: at least the larger operand's volume, at most their sum.
    UnionBetweenMaxAndSum,
    /// Subtract: at most `a`'s volume.
    SubtractAtMostA,
    /// Intersect: at most the smaller operand's volume.
    IntersectAtMostMin,
    /// A rigid transform: the operand's volume.
    VolumeEqualsOperand,
}

impl Derived {
    const ALL: [Self; 4] = [
        Self::UnionBetweenMaxAndSum,
        Self::SubtractAtMostA,
        Self::IntersectAtMostMin,
        Self::VolumeEqualsOperand,
    ];

    /// The relation's name in a case.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::UnionBetweenMaxAndSum => "union_volume_between_max_and_sum",
            Self::SubtractAtMostA => "subtract_volume_at_most_a",
            Self::IntersectAtMostMin => "intersect_volume_at_most_min",
            Self::VolumeEqualsOperand => "volume_equals_operand",
        }
    }

    fn named(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|d| d.name() == name)
    }
}

fn mass_of(b: &Brep) -> Option<scx_mass::Mass> {
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-9).ok()?);
    let mut scratch = Scratch::new();
    scx_mass::mass(
        b,
        &spec,
        &mut scratch,
        &mut Budget::new(1 << 32),
        &Stop::new(),
    )
    .ok()
}

fn changed_from(rec: &Value, key: &str, now: f64, out: &mut Vec<String>) {
    if let Some(was) = num(get(rec, key))
        && (was - now).abs() > 1e-6 * was.abs().max(now.abs()).max(1e-9)
    {
        out.push(format!("{key} {was} -> {now}"));
    }
}

/// Whether the file name `n` ends in `.<ext>` (the corpus's names are lower case).
fn has_ext(n: &str, ext: &str) -> bool {
    Path::new(n).extension().is_some_and(|e| e == ext)
}

/// A file named in a case, under the root: relative, with no `..`.
fn inside(file: &str) -> Read<&str> {
    let ok = !file.is_empty()
        && !file.starts_with('/')
        && !file.contains('\\')
        && !file.contains(':')
        && file
            .split('/')
            .all(|p| !p.is_empty() && p != "." && p != "..");
    if ok {
        Ok(file)
    } else {
        Err(format!("operand file {file}: outside the data").into())
    }
}

/// The case `root/<rel>` read: its JSON, settings, document and operands.
///
/// # Errors
///
/// [`InputError`] where the case or an operand cannot be read, or an operand role repeats.
pub fn load(root: &Path, rel: &str) -> Read<Loaded> {
    let text =
        std::fs::read_to_string(root.join(inside(rel)?)).map_err(|e| format!("{rel}: {e}"))?;
    let case = json::parse(&text).map_err(|e| format!("{rel}: {e}"))?;
    let op_name = word(get(&case, "op"), "op")?;
    let op = Op::named(op_name).ok_or_else(|| format!("op {op_name}: not in the table"))?;
    let s = get(&case, "settings");
    let proofs = match get(s, "proofs").as_str() {
        None => Proofs::default(),
        Some(w) => by_debug(w, &Proofs::ALL, "proofs")?,
    };
    let mut settings = Settings::new().with_proofs(proofs);
    if let Some(budget) = whole(get(s, "budget"), "budget")? {
        settings = settings.with_budget(budget);
    }
    if let Some(seed) = whole(get(s, "seed"), "seed")? {
        settings = settings.with_seed(seed);
    }
    let doc = match num(get(&case, "resolution")) {
        None => Document::default(),
        Some(r) => Document::with_resolution(
            Resolution::new(Length::from_mm(r)).ok_or("resolution: not a resolution")?,
        ),
    };
    let mut roles = BTreeMap::new();
    let mut bodies = Vec::new();
    let mut texts = Vec::new();
    for o in get(&case, "operands")
        .as_array()
        .ok_or("operands: not a list")?
    {
        let role = word(get(o, "role"), "role")?;
        let file = inside(word(get(o, "file"), "file")?)?;
        if let Some(first) = roles.insert(role, file) {
            return Err(format!("duplicate operand role {role}: {first}, then {file}").into());
        }
        let role = role.to_owned();
        let bytes = std::fs::read(root.join(file)).map_err(|e| format!("{file}: {e}"))?;
        if has_ext(file, "scxb") {
            let b = scx_record::decode(&bytes, &doc, scx_record::Limits::default())
                .map_err(|e| format!("{file}: {e}"))?;
            bodies.push((role, b));
        } else {
            let t = String::from_utf8(bytes).map_err(|_| format!("{file}: not UTF-8"))?;
            texts.push((role, t));
        }
    }
    Ok(Loaded {
        name: rel.trim_end_matches(".json").to_owned(),
        op,
        case,
        doc,
        settings,
        bodies,
        texts,
    })
}

/// Replays the case `root/<rel>`: loads it, runs its call and judges the answer.
#[must_use]
pub fn replay(root: &Path, rel: &str, how: Judge) -> Report {
    let case = rel.trim_end_matches(".json").to_owned();
    let input = |op: String, e: InputError| Report {
        case: case.clone(),
        op,
        judged: Judged {
            verdict: Verdict::Input(e.0),
            changed: Vec::new(),
        },
    };
    let loaded = match load(root, rel) {
        Ok(l) => l,
        Err(e) => return input(String::new(), e),
    };
    let op = loaded.op.name().to_owned();
    match loaded.call() {
        Ok(answered) => Report {
            case,
            op,
            judged: loaded.judge(answered, how),
        },
        Err(e) => input(op, e),
    }
}

/// Every case under `root` (`<area>/<case>.json`, the operand folders `bodies` and `step`
/// skipped), sorted.
#[must_use]
pub fn cases(root: &Path) -> Vec<String> {
    let mut out = Vec::new();
    for area in std::fs::read_dir(root).into_iter().flatten().flatten() {
        let p = area.path();
        let Some(an) = p.file_name().and_then(|n| n.to_str()).map(str::to_owned) else {
            continue;
        };
        if !p.is_dir() || matches!(an.as_str(), "bodies" | "step") {
            continue;
        }
        for file in std::fs::read_dir(&p).into_iter().flatten().flatten() {
            if let Some(n) = file.file_name().to_str()
                && has_ext(n, "json")
            {
                out.push(format!("{an}/{n}"));
            }
        }
    }
    out.sort();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn older_step_calls_only_supply_defaults_for_missing_options() {
        let captured = |fields: &str| {
            let text = format!(
                r#"{{"options_debug":["opts: ReadOptions {{ assume_units: Some(Units {{ len: 1.0, ang: 1.0 }}), close_gaps: false, heal: false, surfaces_of_refused: false, proved_to: Document{fields} }}"]}}"#
            );
            Loaded {
                name: String::new(),
                op: Op::StepImport,
                case: json::parse(&text).unwrap(),
                doc: Document::default(),
                settings: Settings::new(),
                bodies: Vec::new(),
                texts: Vec::new(),
            }
        };
        let mut opts =
            scx_step::ReadOptions::default().assuming_units(scx_p21::units::Units::default());
        let before_edges = captured(", closed_models: Solids, max_scan_points: None");
        for case in [
            captured(""),
            captured(", closed_models: Solids"),
            before_edges,
        ] {
            case.same_debug("opts", &opts).unwrap();
        }
        let old = captured("");
        let boundaries = captured(
            ", closed_models: Solids, tessellated_edges: IncludeBoundaries, max_scan_points: None",
        );
        assert!(boundaries.same_debug("opts", &opts).is_err());
        opts.tessellated_edges = scx_step::tessellated::MeshEdges::IncludeBoundaries;
        boundaries.same_debug("opts", &opts).unwrap();
        assert!(old.same_debug("opts", &opts).is_err());
        opts.tessellated_edges = scx_step::tessellated::MeshEdges::WiresAndSets;
        opts.max_scan_points = Some(8);
        assert!(old.same_debug("opts", &opts).is_err());
        opts.max_scan_points = None;
        opts.numbering = scx_step::Numbering::V0_8;
        assert!(old.same_debug("opts", &opts).is_err());
        opts.numbering = scx_step::Numbering::File;
        opts.closed_models = scx_step::ClosedModels::Surfaces;
        assert!(old.same_debug("opts", &opts).is_err());
    }

    #[test]
    fn every_op_reads_back_by_its_name() {
        for op in Op::ALL {
            assert_eq!(Op::named(op.name()), Some(op));
        }
        assert_eq!(Op::named("extrude"), None);
    }

    #[test]
    fn every_derived_relation_reads_back_by_its_name() {
        for d in Derived::ALL {
            assert_eq!(Derived::named(d.name()), Some(d));
        }
    }

    #[test]
    fn a_move_taken_before_there_was_a_choice_at_the_plate_is_as_before() {
        use scx_local::AtPlate;
        assert_eq!(at_plate(&Value::Null).unwrap(), AtPlate::AsBefore);
        for at in [AtPlate::CutIn, AtPlate::Stop, AtPlate::AsBefore] {
            assert_eq!(at_plate(&Value::Text(at.code().into())).unwrap(), at);
        }
        assert!(at_plate(&Value::Text("Stop".into())).is_err());
    }

    #[test]
    fn a_move_taken_before_there_was_a_choice_past_an_end_is_as_before() {
        use scx_local::PastEnd;
        assert_eq!(past_end(&Value::Null).unwrap(), PastEnd::AsBefore);
        for past in [PastEnd::Stop, PastEnd::CutThrough, PastEnd::AsBefore] {
            assert_eq!(past_end(&Value::Text(past.code().into())).unwrap(), past);
        }
        assert!(past_end(&Value::Text("cut through".into())).is_err());
    }

    #[test]
    fn a_move_taken_before_there_was_a_choice_for_chamfers_keeps_their_planes() {
        use scx_local::MovedChamfers;
        assert_eq!(chamfers(&Value::Null).unwrap(), MovedChamfers::KeepPlane);
        for c in MovedChamfers::OFFERED {
            assert_eq!(chamfers(&Value::Text(c.code().into())).unwrap(), c);
        }
        assert!(chamfers(&Value::Text("keep size".into())).is_err());
    }

    /// A recorded blend states the style of its ends (row PF7967); one captured before there was one was
    /// built by the rule before it.
    #[test]
    fn a_recorded_blend_states_the_style_of_its_ends() {
        let read = |extra: &str| {
            let text = format!(
                r#"{{"asks":[],"opts":{{"setbacks":[],"fit":"exact","chamfer_corner":"Mitre","turn":"Mitre","edge_turns":[],"order2_fill":"Planar","taken_whole":"Carry"{extra}}}}}"#
            );
            let case = Loaded {
                name: String::new(),
                op: Op::BlendWith,
                case: json::parse("{}").unwrap(),
                doc: Document::default(),
                settings: Settings::new(),
                bodies: Vec::new(),
                texts: Vec::new(),
            };
            case.blend_args(&json::parse(&text).unwrap())
                .map(|(_, o)| o)
        };
        let opts = read("").unwrap();
        assert_eq!(opts.ends, scx_blend::EndStyle::AsBefore);
        assert!(opts.end_at.is_empty());
        let on = r#","ends":"Square","end_at":[{"edge":3,"vertex":2,"style":"RunOn"}]"#;
        let opts = read(on).unwrap();
        assert_eq!(opts.ends, scx_blend::EndStyle::Square);
        assert_eq!(opts.end_at.len(), 1);
        assert_eq!(opts.end_at[0].edge, EdgeId::from_raw(3));
        assert_eq!(opts.end_at[0].vertex, VertexId::from_raw(2));
        assert_eq!(opts.end_at[0].style, scx_blend::EndStyle::RunOn);
    }

    #[test]
    fn operand_files_stay_inside_the_data() {
        assert!(inside("bodies/ab.scxb").is_ok());
        for bad in [
            "", "/etc/x", "../x", "a/../b", "a//b", "./a", "c:/x", "a\\b",
        ] {
            assert!(inside(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn a_seed_past_two_to_the_53_reads_exactly() {
        let v = json::parse("6840227782638526189").unwrap();
        assert_eq!(whole(&v, "seed").unwrap(), Some(0x5EED_5EED_5EED_5EED));
        assert!(whole(&json::parse("1.5").unwrap(), "seed").is_err());
    }

    #[test]
    fn an_error_with_no_name_reads_by_its_variants() {
        #[derive(Debug)]
        #[allow(dead_code)]
        enum E {
            Refused(Why),
        }
        #[derive(Debug)]
        #[allow(dead_code)]
        enum Why {
            TooThin { face: FaceIdLike, by: f64 },
        }
        #[derive(Debug)]
        struct FaceIdLike;
        let e = E::Refused(Why::TooThin {
            face: FaceIdLike,
            by: 1.0,
        });
        assert_eq!(debug_name(&e), "Refused/TooThin/FaceIdLike");
    }
}
