// Written for solidcorex. Apache-2.0.
//! The pin's defeature and fillet-removal tests (research 81 §57, row `PR6`) replayed through
//! `scx_local::delete_faces`: `crates/kernel/src/delete_face.rs` (16 tests), `issue_3218_defeature_limits.rs`
//! (21), `fillet_removal_check.rs` (13), `issue_3093_extrusion_defeature.rs` (5) and
//! `defeature_glue_failure_goes_on.rs` (1).
//! It also replays the pin's `blend.feature_executive` golden scripts (149, recorded once with the
//! pin's outcomes; [`executive_fixture_cases`]) through `scx_local::defeature`.
//!
//! **What a case is.** One pin test, or one labelled step of it (`<file>::<test>[#step]`). The body
//! is built in scx from the test's stated inputs (`scx_make`, `scx_boolean`, `scx_blend` for the
//! rounds and chamfers the pin asks `fillet` for; a revolve for the turned parts), the named faces
//! are picked by where they lie (as the pin's `faces_where` and `faces_in_band` do), `delete_faces`
//! is asked, and the outcome is judged against the closed form the test states (volume, area, face
//! count) and against the test's assertion. The pin is not run and its numbers are never an
//! expectation. One line per case goes to `defeature_replay_count.txt`.
//!
//! **Classes.**
//! - `match-truth`: built, the contract holds and the volume (and area) meet the closed form;
//! - `match-pin`: built and the test's other assertion holds (a face count, a control body's
//!   volume) where the test states no closed form;
//! - `refused-by-name`: scx refuses by a stable error name where the pin refuses;
//! - `differs`: built a wrong body, built where the pin refuses, or refused where the pin builds;
//! - `unsupported`: scx names the cause unsupported (ending ` pin=refused` or ` pin=built`: what
//!   the pin's test or recorded call does, for the parity table), or the case's input or option
//!   cannot be built here (`not-replayed-...`: the pin's native file or an internal API, with
//!   the reason).
//!
//! **The gate.** The test fails when any line differs from the committed file.
//! `SCX_BLESS_DEFEATURE_REPLAY=1` rewrites it; `SCX_DEFEATURE_REPLAY_ONLY=text` runs the cases
//! whose id holds `text` and prints them.

#![allow(clippy::disallowed_methods)]

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, FaceId};
use scx_local::{DeleteRefusal, Feature, FeatureBody, LocalError, LocalRefusal, Rebuild};
use scx_make::{Span, Turn, Wall};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::boundaries;

const BLESS: &str = "SCX_BLESS_DEFEATURE_REPLAY";
const COUNT: &str = include_str!("defeature_replay_count.txt");
const COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/defeature_replay_count.txt"
);
const ACCURACY: f64 = 1e-10;
const REL: f64 = 1e-8;
const SLACK: f64 = 1e-3;

const D: &str = "delete_face.rs";
const T: &str = "issue_3218_defeature_limits.rs";
const F: &str = "fillet_removal_check.rs";
const X: &str = "issue_3093_extrusion_defeature.rs";
const G: &str = "fork_52bfef0_ring_fillet_removal.rs";
const W: &str = "wr605_ring_fillet_fixtures.rs";

// ---------------------------------------------------------------------------------------
// Outcomes

#[derive(Clone, Debug, PartialEq)]
enum Out {
    MatchTruth(String),
    MatchPin(String),
    Refused(String),
    Differs(String),
    /// scx refuses where the pin builds, on purpose (ruled; the docs/12 slug and scx's cause).
    OnPurpose(String),
    Unsupported(String),
}

impl Out {
    fn line(&self) -> String {
        let (c, w) = match self {
            Self::MatchTruth(w) => ("match-truth", w),
            Self::MatchPin(w) => ("match-pin", w),
            Self::Refused(w) => ("refused-by-name", w),
            Self::Differs(w) => ("differs", w),
            Self::OnPurpose(w) => ("refused-on-purpose", w),
            Self::Unsupported(w) => ("unsupported", w),
        };
        format!("{c} {}", if w.is_empty() { "-" } else { w })
    }
}

type R<T> = Result<T, Out>;

fn unsup(what: &str, e: impl core::fmt::Debug) -> Out {
    let s = format!("{e:?}");
    let s: String = s
        .trim_matches('"')
        .chars()
        .take_while(|c| c.is_alphanumeric() || *c == '_')
        .collect();
    Out::Unsupported(format!("input_{what}_{s}"))
}

/// What the test's assertions say.
#[derive(Clone, Default)]
struct Want {
    vol: Option<f64>,
    area: Option<f64>,
    faces: Option<usize>,
    /// The pin refuses (an error is its assertion).
    refuses: bool,
    /// The values come from a control body, not a closed form.
    control: bool,
    /// The result is a sheet: the solid contract does not apply.
    sheet: bool,
    note: &'static str,
}

impl Want {
    fn vol(v: f64) -> Self {
        Self {
            vol: Some(v),
            ..Self::default()
        }
    }
    fn refuses() -> Self {
        Self {
            refuses: true,
            ..Self::default()
        }
    }
    fn area(mut self, a: f64) -> Self {
        self.area = Some(a);
        self
    }
    fn faces(mut self, n: usize) -> Self {
        self.faces = Some(n);
        self
    }
    fn note(mut self, n: &'static str) -> Self {
        self.note = n;
        self
    }
}

/// The error's stable name: its variant path, and for a gap that does not close, why.
fn err_name(e: &LocalError) -> String {
    let s = format!("{e:?}");
    let mut out = String::new();
    let mut cur = String::new();
    for c in s.chars() {
        if c.is_alphanumeric() || c == '_' {
            cur.push(c);
        } else {
            if !cur.is_empty() {
                if !out.is_empty() {
                    out.push(':');
                }
                out.push_str(&cur);
                cur.clear();
            }
            if c != '(' {
                break;
            }
        }
    }
    if !cur.is_empty() {
        if !out.is_empty() {
            out.push(':');
        }
        out.push_str(&cur);
    }
    if let Some(i) = s.find("why: ") {
        let why: String = s[i + 5..]
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect();
        out.push(':');
        out.push_str(&why);
    }
    out
}

/// A result with the operand and changes the operation built it from, when the case ran it
/// through [`delete`] or [`defeat_features`]: its check is read less what it inherits from the
/// operand (PF2140/PF2144).
struct Built {
    body: Brep,
    from: Option<(Brep, Changes)>,
}

impl From<Brep> for Built {
    fn from(body: Brep) -> Self {
        Self { body, from: None }
    }
}

impl std::ops::Deref for Built {
    type Target = Brep;
    fn deref(&self) -> &Brep {
        &self.body
    }
}

fn judge<B: Into<Built>>(r: Result<B, LocalError>, w: &Want) -> Out {
    match r.map(Into::into) {
        Err(e) => {
            let name = err_name(&e);
            match e.kind() {
                // what the pin's test expects, so the parity table tells a refusal both
                // share from one where the pin builds
                ErrorKind::Unsupported => Out::Unsupported(format!(
                    "{name} pin={}",
                    if w.refuses { "refused" } else { "built" }
                )),
                ErrorKind::Refused if w.refuses => Out::Refused(name),
                ErrorKind::Refused => Out::Differs(format!("refused_{name}")),
                _ => Out::Differs(format!("error_{name}")),
            }
        }
        Ok(Built { body: b, from }) => {
            match &from {
                Some((operand, changes)) => boundaries::look_from(&b, operand, changes),
                None => boundaries::look(&b),
            }
            if w.refuses && w.vol.is_none() {
                return Out::Differs("built_where_the_pin_refuses".to_owned());
            }
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if w.sheet {
                match scx_check::check(&b, &mut cx, scx_check::Scope::Import) {
                    Ok(c) if c.class == scx_check::Class::Sheet && c.is_clean() => {}
                    Ok(c) if c.class == scx_check::Class::Sheet => {
                        return Out::Differs(format!("sheet_findings_{}", c.list.len()));
                    }
                    Ok(c) => return Out::Differs(format!("class_{}", c.class.name())),
                    Err(e) => return Out::Differs(format!("check_{e:?}").replace(' ', "_")),
                }
            } else if let Err(e) = scx_check::contract(&b, &mut cx, scx_check::Contacts::Refused) {
                return Out::Differs(format!("contract_{e:?}").replace(' ', "_"));
            }
            if let Some(v) = w.vol {
                match volume(&b) {
                    Ok(got) => {
                        let rel = (got - v).abs() / v.abs().max(1.0);
                        if rel > REL {
                            return Out::Differs(format!("volume_{rel:.0e}"));
                        }
                    }
                    Err(e) => return Out::Differs(format!("volume_{e}").replace(' ', "_")),
                }
            }
            if let Some(a) = w.area {
                match area(&b) {
                    Ok(got) => {
                        let rel = (got - a).abs() / a.abs().max(1.0);
                        if rel > REL {
                            return Out::Differs(format!("area_{rel:.0e}"));
                        }
                    }
                    Err(e) => return Out::Differs(format!("area_{e}").replace(' ', "_")),
                }
            }
            if let Some(n) = w.faces
                && b.faces().len() != n
            {
                return Out::Differs(format!("faces_{}_not_{n}", b.faces().len()));
            }
            let note = w.note.to_owned();
            if w.vol.is_some() && !w.control || w.area.is_some() && !w.control {
                Out::MatchTruth(note)
            } else {
                Out::MatchPin(note)
            }
        }
    }
}

fn volume(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    match scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(e) => Ok(e.value),
        Err(_) => {
            let enc = scx_mass::enclose_net_volume(b, 1e-3, &mut Budget::unlimited(), &Stop::new())
                .map_err(|e| e.to_string())?;
            Ok(0.5 * (enc.lo + enc.hi))
        }
    }
}

fn area(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| e.to_string())
}

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Built, LocalError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_local::delete_faces(b, faces, &mut cx).map(|d| Built {
        body: d.body,
        from: Some((b.clone(), d.changes)),
    })
}

/// The pin's feature executive (`FeatureExecutive::do_defeature`) on `features`, each its
/// faces by the pin's indices into `f` and its rebuild: scx's [`scx_local::defeature`], with the
/// body and the kept features' indices.
fn defeat(
    b: &Brep,
    f: &[FaceId],
    features: &[(&[usize], Rebuild)],
    stop: &Stop,
) -> R<Result<(Built, Vec<usize>), LocalError>> {
    let mut fs = Vec::with_capacity(features.len());
    for &(ix, rebuild) in features {
        let faces = ix.iter().map(|&i| picked_face(f, i)).collect::<R<_>>()?;
        fs.push(match rebuild {
            Rebuild::PlanarCap => Feature::capped(faces),
            _ => Feature::extended(faces),
        });
    }
    Ok(defeat_features(b, &fs, stop))
}

/// [`scx_local::defeature`] of `fs`: the body and the kept features' indices.
fn defeat_features(
    b: &Brep,
    fs: &[Feature],
    stop: &Stop,
) -> Result<(Built, Vec<usize>), LocalError> {
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    scx_local::defeature(b, fs, &mut cx).map(|d| {
        let kept = d.report.skipped.iter().map(|k| k.item).collect();
        let built = Built {
            body: d.body,
            from: Some((b.clone(), d.changes)),
        };
        (built, kept)
    })
}

/// The pin's `remove_two`: the blocked and the free groove as two features of one call, in
/// either order; the blocked one is kept and the free one comes off.
fn two_grooves(
    cs: &mut Vec<Case>,
    test: &'static str,
    build: impl Fn() -> R<(Brep, Vec<FaceId>, Vec<FaceId>)> + Send + Sync + Copy + 'static,
    want: Want,
) {
    for blocked_first in [true, false] {
        let step = if blocked_first {
            "both_blocked_first"
        } else {
            "both_free_first"
        };
        let want = want.clone();
        case(cs, id(T, test, step), move || {
            let (b, blocked, free) = build()?;
            let (blocked, free) = (Feature::extended(blocked), Feature::extended(free));
            let (fs, kept) = if blocked_first {
                ([blocked, free], 0)
            } else {
                ([free, blocked], 1)
            };
            let r = defeat_features(&b, &fs, &Stop::new());
            Ok(judge_kept(r, &[kept], &want))
        });
    }
}

/// [`judge`] of a defeature that keeps the features `kept` (by index) and builds `want`.
fn judge_kept(r: Result<(Built, Vec<usize>), LocalError>, kept: &[usize], want: &Want) -> Out {
    match r {
        Ok((_, k)) if k != kept => Out::Differs(format!("kept_{k:?}").replace(' ', "")),
        r => judge(r.map(|(b, _)| b), want),
    }
}

// ---------------------------------------------------------------------------------------
// Building

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(n[0], n[1], n[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn world(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn bx(lo: [f64; 3], d: [f64; 3]) -> Brep {
    scx_make::block(
        &world(lo),
        d.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &world(base),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    scx_make::sphere(
        &world(c),
        mm(r),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> R<Brep> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx)
        .map(|d| d.body)
        .map_err(|e| unsup("boolean", e))
}

fn union(a: &Brep, b: &Brep) -> R<Brep> {
    op(a, b, BooleanOp::Union)
}

fn minus(a: &Brep, b: &Brep) -> R<Brep> {
    op(a, b, BooleanOp::Subtract)
}

fn p2(p: (f64, f64)) -> Point2 {
    Point2::new(p.0, p.1)
}

fn ln(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p2(a), p2(b))
}

/// An arc about `c` from `a` to `b`, counterclockwise when `fwd`.
fn arc(c: (f64, f64), a: (f64, f64), b: (f64, f64), fwd: bool) -> Segment {
    Segment::arc(
        p2(c),
        p2(a),
        p2(b),
        if fwd { Sense::Forward } else { Sense::Reversed },
    )
}

/// The segments of the polygon through `pts` (the first point repeated last closes it), turned
/// counterclockwise.
fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    let mut v = pts.to_vec();
    let s: f64 = v
        .windows(2)
        .map(|w| w[0].0 * w[1].1 - w[1].0 * w[0].1)
        .sum();
    if s < 0.0 {
        v.reverse();
    }
    v.windows(2).map(|w| ln(w[0], w[1])).collect()
}

fn region(segs: Vec<Segment>) -> R<Region> {
    Region::new(segs, vec![], Document::default().resolution()).map_err(|e| unsup("region", e))
}

/// The prism of a polygon in the plane of `fr`, from `a` to `b` along its normal.
fn extruded(pts: &[(f64, f64)], fr: &Frame, a: f64, b: f64) -> R<Brep> {
    let doc = Document::default();
    scx_make::extrude(
        &region(poly(pts))?,
        fr,
        Span::new(mm(a), mm(b)),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
    .map_err(|e| unsup("extrude", e))
}

/// A part turned about the world's z from its `(rho, z)` profile; the face of each segment.
fn turned(segs: Vec<Segment>) -> R<(Brep, Vec<Option<FaceId>>)> {
    let doc = Document::default();
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let m = scx_make::revolve(
        &region(segs)?,
        &up,
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| unsup("revolve", e))?;
    let walls = m.faces.walls[0]
        .iter()
        .map(|w| match w {
            Wall::Face(f) => Some(*f),
            _ => None,
        })
        .collect();
    Ok((m.body, walls))
}

fn wall(walls: &[Option<FaceId>], i: usize) -> FaceId {
    walls[i].unwrap()
}

fn extent(b: &Brep, f: FaceId) -> ([f64; 3], [f64; 3]) {
    let e = b.face(f).unwrap().bounding_box().unwrap();
    let (lo, hi) = (e.min(), e.max());
    ([lo.x, lo.y, lo.z], [hi.x, hi.y, hi.z])
}

fn faces_where(b: &Brep, pred: impl Fn([f64; 3], [f64; 3]) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.bounding_box().is_some_and(|e| {
                let (lo, hi) = (e.min(), e.max());
                pred([lo.x, lo.y, lo.z], [hi.x, hi.y, hi.z])
            })
        })
        .map(|f| f.id())
        .collect()
}

/// The faces whose boxes lie inside the box `[a, b]`.
fn faces_in(b: &Brep, a: [f64; 3], c: [f64; 3]) -> Vec<FaceId> {
    faces_where(b, |lo, hi| {
        (0..3).all(|i| lo[i] >= a[i] - SLACK && hi[i] <= c[i] + SLACK)
    })
}

fn picked(fs: Vec<FaceId>, n: usize, what: &str) -> R<Vec<FaceId>> {
    if fs.len() == n {
        Ok(fs)
    } else {
        Err(Out::Unsupported(format!("input_{what}_{}_faces", fs.len())))
    }
}

/// The edges whose start, middle and end points satisfy `f`.
fn edges_where(b: &Brep, f: impl Fn([Point3; 3]) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let (a, z) = (interval.min(), interval.max());
            let pts = [a, 0.5 * (a + z), z].map(|t| curve.point(t));
            f(pts).then_some(e.id())
        })
        .collect()
}

fn blended(b: &Brep, edges: &[EdgeId], size: Size, section: Section) -> R<Brep> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
        .map(|r| r.done.body)
        .map_err(|e: InsertError| unsup("blend", e.name()))
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> R<Brep> {
    if edges.is_empty() {
        return Err(Out::Unsupported("input_no_edges".to_owned()));
    }
    blended(b, edges, Size::Radius(mm(r)), Section::Circle)
}

fn chamfer(b: &Brep, edges: &[EdgeId], d: f64) -> R<Brep> {
    if edges.is_empty() {
        return Err(Out::Unsupported("input_no_edges".to_owned()));
    }
    blended(
        b,
        edges,
        Size::Chamfer(scx_blend::Chamfer::Equal(mm(d))),
        Section::Chord,
    )
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-7
}

// ---------------------------------------------------------------------------------------
// The pin's `.smb` bodies, converted once

/// A body of `tests/data/defeature-inputs/<name>.json.gz` (made once by the pin: its
/// `.smb` read by solidcore and written as its B-rep record, by
/// `scx-pin-record`'s `smb_to_record` example) opened by scx under `Trust::Heal` (a record
/// entity off past its reach is raised to the gap measured and reported, as any caller opening
/// a file it did not make would), and the pin's faces in the pin's own order: `faces[i]` is the
/// record face of the pin's `i`th face. A record the heal would stitch is not replayed: its ids
/// are the stitch's.
fn converted(name: &str) -> R<(Brep, Vec<FaceId>)> {
    converted_with_edges(name).map(|(b, faces, _)| (b, faces))
}

/// [`converted`], with the pin's edges in the pin's own order where the file gives them
/// (`edges[i]` is the record edge of the pin's `i`th edge; empty where it does not).
fn converted_with_edges(name: &str) -> R<(Brep, Vec<FaceId>, Vec<EdgeId>)> {
    use std::io::Read as _;
    let input = |why: String| Out::Unsupported(format!("input_{name}_{why}"));
    let path = format!(
        "{}/tests/data/defeature-inputs/{name}.json.gz",
        env!("CARGO_MANIFEST_DIR")
    );
    let gz = std::fs::File::open(&path).map_err(|e| input(format!("open_{e}")))?;
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .map_err(|e| input(format!("gzip_{e}")))?;
    let j: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| input(format!("json_{e}")))?;
    let tree = super::pin_record::tree(&j["b0"]).map_err(input)?;
    let r =
        scx_import_sc::record::Brep::from_value(&tree).map_err(|e| input(format!("record_{e}")))?;
    let doc = Document::default();
    let opened = scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(&doc))
        .map_err(|e| match e.cause {
            scx_import_sc::OpenCause::Finish(c) => input(format!("finish_{c:?}").replace(' ', "_")),
            _ => input(format!("open_{}_{e}", e.name())),
        })?;
    if opened.stitched.is_some() {
        return Err(input("stitched".to_owned()));
    }
    let faces: Vec<FaceId> = j["faces"]
        .as_array()
        .ok_or_else(|| input("faces".to_owned()))?
        .iter()
        .map(|i| {
            i.as_u64()
                .and_then(|i| opened.index.faces.get(usize::try_from(i).ok()?))
                .copied()
                .ok_or_else(|| input("face_index".to_owned()))
        })
        .collect::<R<_>>()?;
    let edges: Vec<EdgeId> = j["edges"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|i| {
            i.as_u64()
                .and_then(|i| opened.index.edges.get(usize::try_from(i).ok()?))
                .copied()
                .ok_or_else(|| input("edge_index".to_owned()))
        })
        .collect::<R<_>>()?;
    Ok((opened.body, faces, edges))
}

fn picked_face(faces: &[FaceId], i: usize) -> R<FaceId> {
    faces
        .get(i)
        .copied()
        .ok_or_else(|| Out::Unsupported(format!("input_face_{i}_of_{}", faces.len())))
}

/// A case whose pin test runs the feature executive with an option scx has no counterpart for:
/// not replayed as asked, but scx's delete of the faces the features name is run and its result
/// kept beside what the pin's test asserts (`pin`).
fn executive(
    cs: &mut Vec<Case>,
    id: String,
    file: &'static str,
    faces: &'static [usize],
    why: &'static str,
    pin: &'static str,
) {
    case(cs, id, move || {
        let (b, f) = converted(file)?;
        let gone: Vec<FaceId> = faces
            .iter()
            .map(|&i| picked_face(&f, i))
            .collect::<R<_>>()?;
        let scx = match delete(&b, &gone) {
            Ok(r) => {
                volume(&r).map_or_else(|_| "builds".to_owned(), |v| format!("builds_volume_{v:.4}"))
            }
            Err(e) => format!("refused_{}", err_name(&e)),
        };
        Ok(Out::Unsupported(format!(
            "not-replayed-{why}_pin_{pin}_scx_{}",
            scx.replace(' ', "_")
        )))
    });
}

/// `fillet1019`'s volumes with one round taken off, from the pin's model of it
/// (`issue_3218_defeature_limits.rs`, `Model`, `expected`): the frustum of the four walls
/// drafted in by `t` from the `2W` square at `z = 0` to height `H`, less the gaps of the two
/// rounds left and the corner round's, with their overlaps put back. Each gap is integrated
/// across the x- wall by the midpoint rule.
struct Fillet1019 {
    /// The frustum of the four walls, every round off.
    frustum: f64,
    /// The body: `frustum - v3 - v6 - v8 + v36 + v68` (the bottom and top gaps do not meet).
    body: f64,
    /// The bottom round (face 3) off: `frustum - v6 - v8 + v68`.
    without_bottom: f64,
    /// The top round (face 8) off: `frustum - v3 - v6 + v36`.
    without_top: f64,
}

fn fillet1019() -> Fillet1019 {
    let (w, h, top, r) = (25.4_f64, 25.4_f64, 23.177_787_946_441_534_f64, 5.08_f64);
    let t = (w - top) / h;
    let s2 = 1.0 + t * t;
    let s = s2.sqrt();
    let d2 = 1.0 + 2.0 * t * t;
    let cx3 = -w + t * r + r * s;
    let cz8 = h - r;
    let cx8 = -w + t * cz8 + r * s;
    let ax = -w + r * s;
    let g = t * t / s2;
    // the bottom gap's height along x = c + t z
    let h3 = |c: f64| {
        let e = (c - cx3).min(0.0);
        let b = r - t * e;
        let disc = b * b - s2 * e * e;
        e * e / (b + disc.max(0.0).sqrt())
    };
    // the top gap's height along x = c + t z, and the y walls' length over it
    let h8 = |c: f64| {
        let e = c - cx8 + t * cz8;
        let disc = s2 * r * r - e * e;
        let z_up = cz8 + (-(t * e) + disc.max(0.0).sqrt()) / s2;
        let gap = (h - z_up).max(0.0);
        (gap, gap * (2.0 * w - t * (h + z_up)))
    };
    // the corner gap's length along y at x = c
    let lambda = |c: f64| {
        let x = c - ax;
        let a = (-(r * s)).max(x / g);
        let b = g * x;
        let q2 = 1.0 - t * t / d2;
        let q1 = -(2.0 * t * t * x / d2);
        let q0 = x * x * q2 - r * r;
        let root = (q1 * q1 - 4.0 * q2 * q0).max(0.0).sqrt();
        let (y_minus, y_plus) = ((-q1 - root) / (2.0 * q2), (-q1 + root) / (2.0 * q2));
        (b.min(y_minus) - a).max(0.0) + (b - a.max(y_plus)).max(0.0)
    };
    // 2e6 steps: the gaps' kinks make the rule converge as n^-1.5; the body is then within
    // 2e-8 (5e-6 at 2e5), inside the feature body's 1e-8 relative (`FE_FEATURE_TRUTH`)
    let integral = |hi: f64, f: &dyn Fn(f64) -> f64| {
        let n = 2_000_000;
        let step = (hi + w) / f64::from(n);
        (0..n)
            .map(|i| f(-w + (f64::from(i) + 0.5) * step))
            .sum::<f64>()
            * step
    };
    let frustum = 4.0 * (w.powi(3) - (w - t * h).powi(3)) / (3.0 * t);
    let c8 = cx8 - t * h;
    let v3 = integral(cx3, &|c| 2.0 * w * h3(c) - t * h3(c).powi(2));
    let v8 = integral(c8, &|c| h8(c).1);
    let v6 = h * integral(ax, &lambda);
    let v36 = integral(cx3, &|c| lambda(c) * h3(c));
    let v68 = integral(c8, &|c| lambda(c) * h8(c).0);
    Fillet1019 {
        frustum,
        body: frustum - v3 - v6 - v8 + v36 + v68,
        without_bottom: frustum - v6 - v8 + v68,
        without_top: frustum - v3 - v6 + v36,
    }
}

// ---------------------------------------------------------------------------------------
// Cases

struct Case {
    id: String,
    run: Box<dyn Fn() -> Out + Send + Sync>,
}

fn case(cs: &mut Vec<Case>, id: String, f: impl Fn() -> R<Out> + Send + Sync + 'static) {
    cs.push(Case {
        id,
        run: Box::new(move || f().unwrap_or_else(|o| o)),
    });
}

fn skip(cs: &mut Vec<Case>, id: String, why: &'static str) {
    cs.push(Case {
        id,
        run: Box::new(move || Out::Unsupported(format!("not-replayed-{why}"))),
    });
}

/// Builds the body and picks the faces, deletes, and judges.
fn run(
    cs: &mut Vec<Case>,
    id: String,
    want: Want,
    build: impl Fn() -> R<(Brep, Vec<FaceId>)> + Send + Sync + 'static,
) {
    case(cs, id, move || {
        let (b, gone) = build()?;
        Ok(judge(delete(&b, &gone), &want))
    });
}

fn id(file: &str, test: &str, step: &str) -> String {
    if step.is_empty() {
        format!("{file}::{test}")
    } else {
        format!("{file}::{test}#{step}")
    }
}

/// A shaft turned from `(rho, z)` points (counterclockwise), the groove's faces the ones in the
/// band `7.5 < z < 12.5`.
fn groove(pts: &[(f64, f64)]) -> R<(Brep, Vec<FaceId>)> {
    let (b, _) = turned(poly(pts))?;
    let g = faces_where(&b, |lo, hi| lo[2] > 7.5 && hi[2] < 12.5);
    Ok((b, g))
}

const SQUARE: [(f64, f64); 9] = [
    (0.0, 0.0),
    (5.0, 0.0),
    (5.0, 8.0),
    (4.0, 8.0),
    (4.0, 12.0),
    (5.0, 12.0),
    (5.0, 20.0),
    (0.0, 20.0),
    (0.0, 0.0),
];

/// The pin's 1:10 tapered groove: one cone `r = 5 + z / 10` above and below.
const TAPERED: [(f64, f64); 9] = [
    (0.0, 0.0),
    (5.0, 0.0),
    (5.8, 8.0),
    (4.8, 8.0),
    (5.2, 12.0),
    (6.2, 12.0),
    (7.0, 20.0),
    (0.0, 20.0),
    (0.0, 0.0),
];

/// A groove's supports given `given` (lower, upper): the refusal's sufficient reach is held to
/// the closed form (each keeps its reach and takes half the axial shortfall, measured along
/// the slant), then the retry with it is judged as a delete.
fn reach_retry(taper: bool, given: [f64; 2]) -> R<Out> {
    let (b, gone) = groove(if taper { &TAPERED } else { &SQUARE })?;
    let support = |lower: bool| -> R<FaceId> {
        let fs = b
            .faces()
            .filter(|f| {
                !matches!(f.surface(), scx_surface::Surface::Plane(_))
                    && f.bounding_box().is_some_and(|e| {
                        let (lo, hi) = (e.min().z, e.max().z);
                        if lower {
                            hi < 8.0 + SLACK && lo < 1.0
                        } else {
                            lo > 12.0 - SLACK && hi > 19.0
                        }
                    })
            })
            .map(|f| f.id())
            .collect();
        Ok(picked(fs, 1, "support")?[0])
    };
    let s = [support(true)?, support(false)?];
    let within = |r: [f64; 2]| {
        let reach: BTreeMap<FaceId, Length> = [(s[0], mm(r[0])), (s[1], mm(r[1]))].into();
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_local::delete_faces_within(&b, &gone, &reach, &mut cx).map(|d| d.body)
    };
    let supports = match within(given) {
        Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        }))) => supports,
        r => return Ok(judge(r, &Want::refuses())),
    };
    let of = |f: FaceId| {
        supports
            .iter()
            .find(|x| x.face == f)
            .map(|x| x.sufficient.mm())
    };
    let (Some(a), Some(c)) = (of(s[0]), of(s[1])) else {
        return Ok(Out::Differs("sufficient_names_other_faces".to_owned()));
    };
    let slant = if taper {
        scx_num::fmath::hypot(1.0, 0.1)
    } else {
        1.0
    };
    let half = 0.5 * (4.0 - (given[0] + given[1]) / slant) * slant;
    let fits = (a - (given[0] + half)).abs() < 1e-12
        && (c - (given[1] + half)).abs() < 1e-12
        && a / slant + c / slant >= 4.0;
    if !fits {
        return Ok(Out::Differs(format!("sufficient_{a}_{c}")));
    }
    let vol = if taper {
        PI * 20.0 / 3.0 * (25.0 + 35.0 + 49.0)
    } else {
        500.0 * PI
    };
    Ok(judge(within([a, c]), &Want::vol(vol).faces(3)))
}

fn deleted_cases(cs: &mut Vec<Case>) {
    // hemisphere with its rim rounded r1: the tori meets the plane z = 0 and the sphere R5.
    let rim_round = || -> R<(Brep, Vec<FaceId>)> {
        let a = 15.0_f64.sqrt();
        let t2 = (a * 1.25, 1.25);
        let (b, w) = turned(vec![
            ln((0.0, 0.0), (a, 0.0)),
            arc((a, 1.0), (a, 0.0), t2, true),
            arc((0.0, 0.0), t2, (0.0, 5.0), true),
            ln((0.0, 5.0), (0.0, 0.0)),
        ])?;
        let f = wall(&w, 1);
        Ok((b, vec![f]))
    };
    run(
        cs,
        id(
            D,
            "delete_split_rim_keeps_both_supports_and_records_their_sharp_meeting",
            "",
        ),
        Want::vol(250.0 * PI / 3.0).note("revolved_no_seam_split"),
        rim_round,
    );

    // The rounded housing: 12 edges rounded r3.
    let housing = || -> R<(Brep, f64)> {
        let (o, s, r) = ([11.0, -7.0, 4.0], [36.0, 29.0, 24.0], 3.0);
        let block = bx(o, s);
        let all = edges_where(&block, |_| true);
        let rounded = round(&block, &all, r)?;
        let v = volume(&rounded).map_err(|e| Out::Unsupported(format!("input_volume_{e}")))?;
        Ok((rounded, v))
    };
    case(
        cs,
        id(
            D,
            "delete_one_round_or_its_ball_corner_on_a_rounded_housing",
            "strip",
        ),
        move || {
            let (o, s, r) = ([11.0, -7.0, 4.0], [36.0, 29.0, 24.0], 3.0);
            let (input, _) = housing()?;
            let block = bx(o, s);
            let strip_y = o[1] + s[1] / 2.0;
            let remaining = edges_where(&block, |p| {
                !(near(p[1].x, o[0]) && near(p[1].z, o[2]) && near(p[1].y, strip_y))
            });
            let control = round(&block, &remaining, r)?;
            let want = volume(&control).map_err(|e| Out::Unsupported(format!("input_{e}")))?;
            let strip = picked(
                faces_where(&input, |lo, hi| {
                    lo[0] >= o[0] - SLACK
                        && hi[0] <= o[0] + r + SLACK
                        && lo[2] >= o[2] - SLACK
                        && hi[2] <= o[2] + r + SLACK
                        && hi[1] - lo[1] > 20.0
                }),
                1,
                "strip",
            )?;
            let w = Want {
                vol: Some(want),
                faces: Some(control.faces().len()),
                control: true,
                ..Want::default()
            };
            Ok(judge(delete(&input, &strip), &w))
        },
    );
    case(
        cs,
        id(
            D,
            "delete_one_round_or_its_ball_corner_on_a_rounded_housing",
            "ball_corner",
        ),
        move || {
            let (o, r) = ([11.0, -7.0, 4.0], 3.0);
            let (input, v0) = housing()?;
            let corner = picked(
                faces_in(
                    &input,
                    [o[0] - 1.0, o[1] - 1.0, o[2] - 1.0],
                    [o[0] + r + 3.0, o[1] + r + 3.0, o[2] + r + 3.0],
                ),
                1,
                "corner",
            )?;
            let gained = r.powi(3) * (2.0 - 2.0_f64.sqrt() - PI / 6.0);
            Ok(judge(delete(&input, &corner), &Want::vol(v0 + gained)))
        },
    );

    // A planar cylinder cap: the wall's neighbour never closes it.
    run(
        cs,
        id(
            D,
            "deleting_a_planar_cylinder_cap_explains_the_healing_limit",
            "",
        ),
        Want::refuses(),
        || {
            let b = cyl([0.0; 3], 10.0, 20.0);
            let cap = picked(faces_where(&b, |lo, _| lo[2] > 19.0), 1, "cap")?;
            Ok((b, cap))
        },
    );

    // Ball on a plate, the root round r1 deleted: 464 pi / 3 and 176 pi.
    run(
        cs,
        id(
            D,
            "delete_step_ball_root_grows_its_spherical_support_back_to_the_plate",
            "",
        ),
        Want::vol(464.0 * PI / 3.0)
            .area(176.0 * PI)
            .note("revolved_no_seam_split"),
        || {
            let (b, w) = turned(vec![
                ln((0.0, -2.0), (8.0, -2.0)),
                ln((8.0, -2.0), (8.0, 0.0)),
                ln((8.0, 0.0), (4.0, 0.0)),
                arc((4.0, 1.0), (4.0, 0.0), (3.0, 1.0), false),
                arc((0.0, 1.0), (3.0, 1.0), (0.0, 4.0), true),
                ln((0.0, 4.0), (0.0, -2.0)),
            ])?;
            Ok((b, vec![wall(&w, 3)]))
        },
    );

    // The stepped block with rounded corners, a bore and the rim round across five faces.
    run(
        cs,
        id(
            D,
            "delete_open_rim_of_step_block_keeps_the_unselected_bore",
            "",
        ),
        Want::vol(8.0 * (240.0 - 2.0 * 9.0 * (1.0 - PI / 4.0) - PI * 1.5625)),
        || {
            let block = bx([0.0; 3], [20.0, 12.0, 8.0]);
            let corners = edges_where(&block, |p| {
                near(p[1].x, 20.0) && (near(p[1].y, 0.0) || near(p[1].y, 12.0)) && near(p[1].z, 4.0)
            });
            let b = round(&block, &corners, 3.0)?;
            let drilled = minus(&b, &cyl([10.0, 6.0, -1.0], 1.25, 10.0))?;
            // The pin's rim is the tangent chain from (10, 0, 8): it stops at the sharp
            // corners on x = 0, so that edge is not rounded.
            let rim = edges_where(&drilled, |p| {
                p.iter().all(|q| near(q.z, 8.0))
                    && !p.iter().all(|q| near(q.x, 0.0))
                    && !p
                        .iter()
                        .all(|q| ((q.x - 10.0).hypot(q.y - 6.0) - 1.25).abs() < 1e-6)
            });
            let rounded = round(&drilled, &rim, 1.0)?;
            let gone = picked(
                faces_where(&rounded, |lo, hi| {
                    lo[2] > 6.9 && hi[2] < 8.0 + SLACK && hi[2] - lo[2] > 0.5
                }),
                5,
                "rim_rounds",
            )?;
            Ok((rounded, gone))
        },
    );

    // The ring groove on a shaft.
    run(
        cs,
        id(
            D,
            "deleting_ring_groove_faces_restores_the_shaft_and_tracks_both_supports",
            "",
        ),
        Want::vol(500.0 * PI).faces(3),
        || groove(&SQUARE),
    );

    // A round between a post and a spherical cap (curved supports).
    run(
        cs,
        id(
            D,
            "deleting_a_round_between_curved_supports_restores_the_sharp_rim",
            "",
        ),
        Want::vol(340.0 * PI / 3.0).note("revolved_no_seam_split"),
        || {
            let s7 = 7.0_f64.sqrt();
            let c = (3.0, 3.0 + s7);
            let t1 = (4.0, 3.0 + s7);
            let t2 = (3.75, 3.0 + 1.25 * s7);
            let (b, w) = turned(vec![
                ln((0.0, 0.0), (4.0, 0.0)),
                ln((4.0, 0.0), t1),
                arc(c, t1, t2, true),
                arc((0.0, 3.0), t2, (0.0, 8.0), true),
                ln((0.0, 8.0), (0.0, 0.0)),
            ])?;
            Ok((b, vec![wall(&w, 2)]))
        },
    );

    // Four bottom edges rounded r2 on a 25 x 25 x 10 box: the four rounds go.
    run(
        cs,
        id(D, "issue1557_delete_closed_fillet_ring_keeps_the_floor", ""),
        Want::vol(6250.0).faces(6),
        || {
            let b = bx([0.0; 3], [25.0, 25.0, 10.0]);
            let e = edges_where(&b, |p| p.iter().all(|q| near(q.z, 0.0)));
            let rounded = round(&b, &e, 2.0)?;
            let gone = picked(
                faces_where(&rounded, |lo, hi| {
                    hi[2] - lo[2] > 0.05 && hi[2] <= 2.0 + SLACK
                }),
                4,
                "rounds",
            )?;
            Ok((rounded, gone))
        },
    );

    // Fillet, chamfer, through hole, blind hole, boss, and the refusals.
    let b40 = || bx([0.0; 3], [40.0, 30.0, 20.0]);
    let top_edge = |b: &Brep| edges_where(b, |p| near(p[1].y, 30.0) && near(p[1].z, 20.0));
    run(
        cs,
        id(D, "delete_fillet_chamfer_hole_and_boss_faces", "fillet"),
        Want::vol(24000.0).faces(6),
        move || {
            let b = b40();
            let r = round(&b, &top_edge(&b), 5.0)?;
            let f = picked(
                faces_in(&r, [-1.0, 25.0, 15.0], [41.0, 30.0, 20.0]),
                1,
                "round",
            )?;
            Ok((r, f))
        },
    );
    run(
        cs,
        id(D, "delete_fillet_chamfer_hole_and_boss_faces", "chamfer"),
        Want::vol(24000.0).faces(6),
        move || {
            let b = b40();
            let r = chamfer(&b, &top_edge(&b), 4.0)?;
            let f = picked(
                faces_in(&r, [-1.0, 26.0, 16.0], [41.0, 30.0, 20.0]),
                1,
                "chamfer",
            )?;
            Ok((r, f))
        },
    );
    let plate = || bx([0.0; 3], [40.0, 30.0, 10.0]);
    run(
        cs,
        id(
            D,
            "delete_fillet_chamfer_hole_and_boss_faces",
            "through_hole",
        ),
        Want::vol(12000.0),
        move || {
            let b = minus(&plate(), &cyl([20.0, 15.0, -1.0], 4.0, 12.0))?;
            let f = faces_in(&b, [16.0, 11.0, -0.1], [24.0, 19.0, 10.1]);
            Ok((b, f))
        },
    );
    run(
        cs,
        id(D, "delete_fillet_chamfer_hole_and_boss_faces", "blind_hole"),
        Want::vol(12000.0),
        move || {
            let b = minus(&plate(), &cyl([20.0, 15.0, 4.0], 3.0, 7.0))?;
            let f = faces_in(&b, [17.0, 12.0, 3.9], [23.0, 18.0, 10.1]);
            Ok((b, f))
        },
    );
    run(
        cs,
        id(D, "delete_fillet_chamfer_hole_and_boss_faces", "boss"),
        Want::vol(12000.0),
        move || {
            let b = union(&plate(), &cyl([10.0, 10.0, 10.0], 3.0, 5.0))?;
            let f = faces_in(&b, [7.0, 7.0, 9.9], [13.0, 13.0, 15.1]);
            Ok((b, f))
        },
    );
    run(
        cs,
        id(
            D,
            "delete_fillet_chamfer_hole_and_boss_faces",
            "curved_neighbour_refused",
        ),
        Want::refuses(),
        move || {
            let b = b40();
            let r = round(&b, &top_edge(&b), 5.0)?;
            let top = picked(
                faces_where(&r, |lo, hi| {
                    (lo[2] - 20.0).abs() < SLACK && (hi[2] - 20.0).abs() < SLACK && hi[1] < 26.0
                }),
                1,
                "top",
            )?;
            Ok((r, top))
        },
    );
    run(
        cs,
        id(
            D,
            "delete_fillet_chamfer_hole_and_boss_faces",
            "one_box_face_refused",
        ),
        Want::refuses(),
        move || {
            let b = plate();
            let top = picked(
                faces_where(&b, |lo, _| (lo[2] - 10.0).abs() < SLACK),
                1,
                "top",
            )?;
            Ok((b, top))
        },
    );
    run(
        cs,
        id(
            D,
            "delete_fillet_chamfer_hole_and_boss_faces",
            "every_face_refused",
        ),
        Want::refuses(),
        move || {
            let b = plate();
            let all = b.faces().map(|f| f.id()).collect();
            Ok((b, all))
        },
    );

    // The bevel between a plate and a ball.
    let bevel = || -> R<(Brep, Vec<Option<FaceId>>)> {
        turned(vec![
            ln((0.0, -2.0), (8.0, -2.0)),
            ln((8.0, -2.0), (8.0, 0.0)),
            ln((8.0, 0.0), (4.0, 0.0)),
            ln((4.0, 0.0), (3.0, 1.0)),
            arc((0.0, 1.0), (3.0, 1.0), (0.0, 4.0), true),
            ln((0.0, 4.0), (0.0, -2.0)),
        ])
    };
    run(
        cs,
        id(
            D,
            "deleting_a_bevel_keeps_the_ball_and_plate_face_origins",
            "",
        ),
        Want::vol(464.0 * PI / 3.0).faces(4),
        move || {
            let (b, w) = bevel()?;
            Ok((b, vec![wall(&w, 3)]))
        },
    );
    run(
        cs,
        id(
            T,
            "the_bevel_between_a_ball_and_a_plate_leaves_one_sharp_circle",
            "no_cavity",
        ),
        Want::vol(464.0 * PI / 3.0).area(176.0 * PI).faces(4),
        move || {
            let (b, w) = bevel()?;
            Ok((b, vec![wall(&w, 3)]))
        },
    );
    for (r, z, name) in [
        (0.1_f64, -1.0_f64, "cavity_r0.1_z-1"),
        (0.1, -0.105, "cavity_r0.1_z-0.105"),
    ] {
        run(
            cs,
            id(
                T,
                "the_bevel_between_a_ball_and_a_plate_leaves_one_sharp_circle",
                name,
            ),
            Want::vol((464.0 - 4.0 * r.powi(3)) * PI / 3.0).area((176.0 + 4.0 * r * r) * PI),
            move || {
                let (b, w) = bevel()?;
                let cone = wall(&w, 3);
                let b = minus(&b, &ball([3.4, 0.0, z], r))?;
                // The cone face is the one face with the cone's box.
                let _ = cone;
                let g = picked(
                    faces_where(&b, |lo, hi| {
                        lo[0] >= -4.0 - SLACK
                            && lo[2] >= -SLACK
                            && hi[2] <= 1.0 + SLACK
                            && hi[0] <= 4.0 + SLACK
                            && lo[0] < -2.9
                            && hi[2] - lo[2] > 0.9
                    }),
                    1,
                    "bevel",
                )?;
                Ok((b, g))
            },
        );
    }
    for (z, name) in [
        (-0.1_f64, "cavity_z-0.1"),
        (0.0, "cavity_z0"),
        (0.25, "cavity_z0.25"),
    ] {
        run(
            cs,
            id(
                T,
                "a_cavity_in_the_removed_bevel_keeps_the_original_body",
                name,
            ),
            Want::refuses(),
            move || {
                let (b, _) = bevel()?;
                let b = minus(&b, &ball([3.4, 0.0, z], 0.1))?;
                let g = picked(
                    faces_where(&b, |lo, hi| {
                        lo[0] < -2.9
                            && lo[0] >= -4.0 - SLACK
                            && lo[2] >= -SLACK
                            && hi[2] <= 1.0 + SLACK
                            && hi[2] - lo[2] > 0.9
                    }),
                    1,
                    "bevel",
                )?;
                Ok((b, g))
            },
        );
    }
    skip(
        cs,
        id(
            T,
            "a_cavity_in_the_removed_bevel_keeps_the_original_body",
            "turned_cavity_sphere",
        ),
        "transform_to_turn_the_cavity_sphere",
    );

    // V notch, V groove, two surfaces, sheet, two grooves, ridge, tube.
    let block = || bx([0.0; 3], [40.0, 20.0, 10.0]);
    let notch = move || -> R<(Brep, Vec<FaceId>)> {
        let wedge = extruded(
            &[(14.0, -1.0), (26.0, -1.0), (20.0, 5.0), (14.0, -1.0)],
            &world([0.0, 0.0, -1.0]),
            0.0,
            12.0,
        )?;
        let b = minus(&block(), &wedge)?;
        let sides = faces_where(&b, |lo, hi| {
            lo[0] >= 15.0 - SLACK
                && hi[0] <= 25.0 + SLACK
                && hi[1] <= 5.0 + SLACK
                && hi[2] - lo[2] > 9.0
        });
        Ok((b, sides))
    };
    run(
        cs,
        id(
            D,
            "deleting_a_v_notch_or_groove_extends_the_plane_across_it",
            "notch",
        ),
        Want::vol(8000.0).faces(6),
        notch,
    );
    run(
        cs,
        id(
            D,
            "deleting_a_v_notch_or_groove_extends_the_plane_across_it",
            "groove",
        ),
        Want::vol(8000.0).faces(6),
        move || {
            let cutter = extruded(
                &[(4.0, 11.0), (16.0, 11.0), (10.0, 5.0), (4.0, 11.0)],
                &frame([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                0.0,
                42.0,
            )?;
            let b = minus(&block(), &cutter)?;
            let walls = faces_where(&b, |lo, hi| {
                hi[0] - lo[0] > 39.0
                    && lo[2] >= 5.0 - SLACK
                    && hi[2] - lo[2] > 1e-6
                    && hi[1] > 4.0
                    && lo[1] > 4.0 - SLACK
                    && hi[1] < 16.0
            });
            Ok((b, walls))
        },
    );
    run(
        cs,
        id(
            D,
            "filling_across_faces_on_two_surfaces_remakes_their_pcurves",
            "",
        ),
        Want::vol(8000.0).faces(6).note("halves_unrotated"),
        || {
            let wedge = extruded(
                &[(14.0, -1.0), (26.0, -1.0), (20.0, 5.0), (14.0, -1.0)],
                &world([0.0, 0.0, -1.0]),
                0.0,
                12.0,
            )?;
            let left = minus(&bx([0.0; 3], [20.0, 20.0, 10.0]), &wedge)?;
            let right = minus(&bx([20.0, 0.0, 0.0], [20.0, 20.0, 10.0]), &wedge)?;
            let b = union(&left, &right)?;
            let sides = faces_where(&b, |lo, hi| {
                lo[0] >= 15.0 - SLACK
                    && hi[0] <= 25.0 + SLACK
                    && hi[1] <= 5.0 + SLACK
                    && hi[2] - lo[2] > 9.0
            });
            Ok((b, sides))
        },
    );
    case(
        cs,
        id(D, "deleting_on_a_sheet_leaves_its_free_boundary_open", ""),
        || {
            let plate = bx([0.0; 3], [40.0, 20.0, 10.0]);
            let e = edges_where(&plate, |p| near(p[1].y, 0.0) && near(p[1].z, 0.0));
            let cham = chamfer(&plate, &e, 2.0)?;
            let top = picked(
                faces_where(&cham, |lo, _| (lo[2] - 10.0).abs() < SLACK),
                1,
                "top",
            )?;
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let open = scx_local::remove_faces(&cham, &top, &mut cx)
                .map_err(|e| Out::Unsupported(format!("input_remove_{}", err_name(&e))))?;
            let sheet = open.done.body;
            let bevel = picked(
                faces_in(&sheet, [-1.0, 0.0, 0.0], [41.0, 2.0, 2.0])
                    .into_iter()
                    .filter(|f| {
                        let (lo, hi) = extent(&sheet, *f);
                        hi[0] - lo[0] > 39.0 && hi[1] - lo[1] > 1.0 && hi[2] - lo[2] > 1.0
                    })
                    .collect(),
                1,
                "bevel",
            )?;
            let w = Want {
                faces: Some(5),
                sheet: true,
                ..Want::default()
            };
            Ok(judge(delete(&sheet, &bevel), &w))
        },
    );
    run(
        cs,
        id(D, "two_grooves_beside_one_strip_both_fill", ""),
        Want::vol(12000.0).faces(6),
        || {
            let block = bx([0.0; 3], [40.0, 30.0, 10.0]);
            let fr = frame([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            let g1 = extruded(
                &[(3.0, 11.0), (13.0, 11.0), (8.0, 6.0), (3.0, 11.0)],
                &fr,
                0.0,
                42.0,
            )?;
            let g2 = extruded(
                &[(17.0, 11.0), (27.0, 11.0), (22.0, 6.0), (17.0, 11.0)],
                &fr,
                0.0,
                42.0,
            )?;
            let b = minus(&minus(&block, &g1)?, &g2)?;
            // The four walls, each 4 high: a face box carries the zone, so a top piece's box
            // has a small height too and must not pass for a wall.
            let walls = picked(
                faces_where(&b, |lo, hi| {
                    hi[0] - lo[0] > 39.0
                        && lo[2] >= 6.0 - SLACK
                        && hi[2] - lo[2] > 1.0
                        && hi[2] <= 10.0 + SLACK
                }),
                4,
                "walls",
            )?;
            Ok((b, walls))
        },
    );
    run(
        cs,
        id(D, "delete_a_round_ending_on_a_ridge", ""),
        Want::vol(37.0 * 26.0 / 2.0 * 50.0 + 20.0 * 5.0 * 26.0),
        || {
            // The wedge: x <= 0, z >= 0, under the slope from (0, 26) to (-37, 0); y -40..10.
            let fr = frame([0.0, -40.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
            let wedge = extruded(
                &[(0.0, 0.0), (-37.0, 0.0), (0.0, -26.0), (0.0, 0.0)],
                &fr,
                0.0,
                50.0,
            )?;
            let ribbed = union(&wedge, &bx([0.0, -22.5, 0.0], [20.0, 5.0, 26.0]))?;
            let e = edges_where(&ribbed, |p| {
                near(p[1].x, 0.0) && near(p[1].y, -22.5) && near(p[1].z, 13.0)
            });
            let rounded = round(&ribbed, &e, 2.0)?;
            let g = picked(
                faces_in(&rounded, [-0.1, -24.6, -0.1], [2.1, -22.4, 26.1]),
                1,
                "round",
            )?;
            Ok((rounded, g))
        },
    );
    run(
        cs,
        id(D, "unclosable_gap_refusal_omits_internal_brep_text", ""),
        Want::refuses(),
        || {
            let tube = minus(
                &cyl([0.0; 3], 10.0, 20.0),
                &cyl([0.0, 0.0, -1.0], 6.0, 22.0),
            )?;
            let w = picked(
                faces_where(&tube, |lo, hi| hi[0] - lo[0] > 19.0 && hi[2] - lo[2] > 19.0),
                1,
                "outer_wall",
            )?;
            Ok((tube, w))
        },
    );
    skip(
        cs,
        id(
            D,
            "filling_across_faces_on_two_surfaces_remakes_their_pcurves",
            "pcurve_agreement",
        ),
        "record_agreement_check_is_the_pin_internal",
    );
}

fn limits_cases(cs: &mut Vec<Case>) {
    // The groove family: revolved shafts, the faces of z in (7.5, 12.5) deleted.
    for (name, pts, vol) in [
        ("square", SQUARE.to_vec(), 500.0 * PI),
        (
            "vee",
            vec![
                (0.0, 0.0),
                (5.0, 0.0),
                (5.0, 8.0),
                (4.0, 10.0),
                (5.0, 12.0),
                (5.0, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ],
            500.0 * PI,
        ),
        (
            "tapered",
            vec![
                (0.0, 0.0),
                (5.0, 0.0),
                (5.8, 8.0),
                (4.8, 8.0),
                (5.2, 12.0),
                (6.2, 12.0),
                (7.0, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ],
            PI * 20.0 / 3.0 * (25.0 + 35.0 + 49.0),
        ),
        (
            "bore",
            vec![
                (7.0, 0.0),
                (3.0, 0.0),
                (3.0, 8.0),
                (4.0, 8.0),
                (4.0, 12.0),
                (3.0, 12.0),
                (3.0, 20.0),
                (7.0, 20.0),
                (7.0, 0.0),
            ],
            PI * 20.0 * (49.0 - 9.0),
        ),
    ] {
        run(
            cs,
            id(
                T,
                "both_circles_bound_one_wall_on_a_shaft_frustum_or_bore",
                name,
            ),
            Want::vol(vol).faces(if name == "bore" { 4 } else { 3 }),
            move || groove(&pts),
        );
    }
    run(
        cs,
        id(
            T,
            "both_circles_bound_one_wall_on_a_shaft_frustum_or_bore",
            "round",
        ),
        Want::vol(500.0 * PI).faces(3),
        || {
            let (b, _) = turned(vec![
                ln((0.0, 0.0), (5.0, 0.0)),
                ln((5.0, 0.0), (5.0, 8.0)),
                arc((5.0, 10.0), (5.0, 8.0), (5.0, 12.0), false),
                ln((5.0, 12.0), (5.0, 20.0)),
                ln((5.0, 20.0), (0.0, 20.0)),
                ln((0.0, 20.0), (0.0, 0.0)),
            ])?;
            let g = faces_where(&b, |lo, hi| lo[2] > 7.5 && hi[2] < 12.5);
            Ok((b, g))
        },
    );
    run(
        cs,
        id(
            T,
            "cylinder_and_cone_continue_to_the_circle_where_they_meet",
            "",
        ),
        Want::vol(PI * (250.0 + 10.0 / 3.0 * (25.0 + 37.5 + 56.25))).faces(4),
        || {
            groove(&[
                (0.0, 0.0),
                (5.0, 0.0),
                (5.0, 8.0),
                (4.0, 8.0),
                (4.0, 12.0),
                (5.5, 12.0),
                (7.5, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ])
        },
    );
    run(
        cs,
        id(
            T,
            "supports_that_cannot_reach_each_other_leave_the_groove_unchanged",
            "unequal_radii",
        ),
        Want::refuses(),
        || {
            groove(&[
                (0.0, 0.0),
                (5.0, 0.0),
                (5.0, 8.0),
                (4.0, 8.0),
                (4.0, 12.0),
                (6.0, 12.0),
                (6.0, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ])
        },
    );
    // The reach option (`PT39`): the reach that is enough, then the retry with it.
    for (step, given) in [
        ("reach_0.25_0.25", [0.25, 0.25]),
        ("reach_0.25_1.25", [0.25, 1.25]),
        ("reach_taper", [0.001, 0.003]),
    ] {
        case(
            cs,
            id(
                T,
                "supports_that_cannot_reach_each_other_leave_the_groove_unchanged",
                step,
            ),
            move || reach_retry(step == "reach_taper", given),
        );
    }
    // The step groove (blocked) and the independent square groove.
    let stepped = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 8.0),
        (4.0, 8.0),
        (4.0, 12.0),
        (6.0, 12.0),
        (6.0, 15.0),
        (5.0, 15.0),
        (5.0, 17.0),
        (6.0, 17.0),
        (6.0, 20.0),
        (0.0, 20.0),
        (0.0, 0.0),
    ];
    run(
        cs,
        id(
            T,
            "a_refused_step_groove_still_allows_the_independent_square_groove_in_either_order",
            "blocked_alone",
        ),
        Want::refuses(),
        move || groove(&stepped),
    );
    run(
        cs,
        id(
            T,
            "a_refused_step_groove_still_allows_the_independent_square_groove_in_either_order",
            "free_alone",
        ),
        Want::vol(PI * (8.0 * 25.0 + 4.0 * 16.0 + 8.0 * 36.0)),
        move || {
            let (b, _) = turned(poly(&stepped))?;
            let g = faces_where(&b, |lo, hi| lo[2] > 14.5 && hi[2] < 17.5);
            Ok((b, g))
        },
    );
    two_grooves(
        cs,
        "a_refused_step_groove_still_allows_the_independent_square_groove_in_either_order",
        move || {
            let (b, _) = turned(poly(&stepped))?;
            let blocked = faces_where(&b, |lo, hi| lo[2] > 7.5 && hi[2] < 12.5);
            let free = faces_where(&b, |lo, hi| lo[2] > 14.5 && hi[2] < 17.5);
            Ok((b, blocked, free))
        },
        Want::vol(PI * (8.0 * 25.0 + 4.0 * 16.0 + 8.0 * 36.0)).faces(7),
    );
    // The sleeve with its inward lip.
    let sleeve = [
        (0.0, 0.0),
        (8.0, 0.0),
        (8.0, 11.0),
        (4.5, 11.0),
        (4.5, 10.0),
        (7.0, 10.0),
        (7.0, 1.0),
        (5.0, 1.0),
        (5.0, 8.0),
        (4.0, 8.0),
        (4.0, 12.0),
        (5.0, 12.0),
        (5.0, 15.0),
        (4.0, 15.0),
        (4.0, 17.0),
        (5.0, 17.0),
        (5.0, 20.0),
        (0.0, 20.0),
        (0.0, 0.0),
    ];
    // The pin names the lip's face the healed r = 5 wall cuts: in the lip's band, with
    // points on either side of r = 5.
    case(
        cs,
        id(
            T,
            "a_sleeve_blocks_one_groove_and_the_other_still_comes_off",
            "blocked_alone",
        ),
        move || {
            let (b, _) = turned(poly(&sleeve))?;
            let r = delete(&b, &sleeve_groove(&b));
            if let Err(LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::PatchIntersectsFace { face },
            ))) = &r
            {
                let pts: Vec<Point3> = b
                    .face(*face)
                    .unwrap()
                    .uses()
                    .map(|u| u.start().point())
                    .collect();
                let rho = |p: &Point3| p.x.hypot(p.y);
                let lip = pts.iter().all(|p| (9.5..11.5).contains(&p.z))
                    && pts.iter().any(|p| rho(p) < 5.0)
                    && pts.iter().any(|p| rho(p) > 5.0);
                if !lip {
                    return Ok(Out::Differs("refused_naming_a_face_off_the_lip".to_owned()));
                }
            }
            Ok(judge(r, &Want::refuses()))
        },
    );
    run(
        cs,
        id(
            T,
            "a_sleeve_blocks_one_groove_and_the_other_still_comes_off",
            "free_alone",
        ),
        Want::vol(PI * (500.0 - 4.0 * 9.0 + 39.0 + 9.0 * 15.0 + (64.0 - 4.5 * 4.5))),
        move || {
            let (b, _) = turned(poly(&sleeve))?;
            let g = faces_where(&b, |lo, hi| lo[2] > 14.5 && hi[2] < 17.5);
            Ok((b, g))
        },
    );
    two_grooves(
        cs,
        "a_sleeve_blocks_one_groove_and_the_other_still_comes_off",
        move || {
            let (b, _) = turned(poly(&sleeve))?;
            let blocked = sleeve_groove(&b);
            let free = faces_where(&b, |lo, hi| lo[2] > 14.5 && hi[2] < 17.5);
            Ok((b, blocked, free))
        },
        Want::vol(PI * (500.0 - 4.0 * 9.0 + 39.0 + 9.0 * 15.0 + (64.0 - 4.5 * 4.5))).faces(13),
    );
    // A ball inside the missing material.
    run(
        cs,
        id(
            T,
            "a_ball_wholly_inside_the_missing_material_keeps_its_region",
            "",
        ),
        Want::refuses(),
        || {
            let (shaft, _) = turned(poly(&SQUARE))?;
            let b = union(&shaft, &ball([4.5, 0.0, 10.0], 0.2))?;
            let g = faces_where(&b, |lo, hi| {
                lo[2] > 7.5 && hi[2] < 12.5 && hi[0] - lo[0] > 1.0
            });
            Ok((b, g))
        },
    );
    // The through hole in a plate: the two caps fill separately.
    run(
        cs,
        id(
            T,
            "the_two_caps_of_a_through_hole_fill_the_plate_separately",
            "",
        ),
        Want::vol(6000.0).area(3100.0).faces(6),
        || {
            let b = minus(
                &bx([0.0; 3], [40.0, 30.0, 5.0]),
                &cyl([20.0, 15.0, -1.0], 5.0, 7.0),
            )?;
            let g = faces_in(&b, [15.0, 10.0, -0.1], [25.0, 20.0, 5.1]);
            Ok((b, g))
        },
    );
    // The rib: the coplanar shoulders.
    let rib = || -> R<(Brep, Vec<FaceId>)> {
        let b = extruded(
            &[
                (-5.0, 0.0),
                (5.0, 0.0),
                (5.0, 3.0),
                (1.0, 3.0),
                (1.0, 4.0),
                (-1.0, 4.0),
                (-1.0, 3.0),
                (-5.0, 3.0),
                (-5.0, 0.0),
            ],
            &world([0.0; 3]),
            0.0,
            10.0,
        )?;
        let g = faces_where(&b, |lo, hi| 0.5 * (lo[1] + hi[1]) > 3.25);
        Ok((b, g))
    };
    for step in ["reach_0.5", "reach_1.0"] {
        run(
            cs,
            id(
                T,
                "rib_shoulders_that_just_meet_leave_the_patch_open_at_a_tangent_edge",
                step,
            ),
            Want {
                vol: Some(300.0),
                refuses: true,
                note: "pin_refuses_the_reach_scx_builds_the_slab",
                ..Want::default()
            },
            rib,
        );
    }
    // The pin's `.smb` bodies, read once by the pin and converted to its record (docs/research/88
    // record-small slice 4): the feature executive's options are the pin's, scx has none, so a
    // case is replayed as the plain delete of the faces its features name, and says what scx does
    // beside what the pin's test asserts.
    let t = |name: &'static str| id(T, name, "");
    // a box face is no feature: the pin refuses it as not enclosed, and so does scx's delete
    case(cs, t("a_box_face_is_refused_as_not_enclosed"), || {
        let (b, f) = converted("box_with_large_fillet")?;
        Ok(judge(delete(&b, &[picked_face(&f, 0)?]), &Want::refuses()))
    });
    // a planar cap on the large fillet's loop: its cycle runs round the fillet's ends, off every
    // plane, and the one feature kept refuses the call with its limit (the pin keeps the
    // construction's error as the refusal's cause; scx's refusal names the piece)
    for name in [
        "a_planar_cap_on_a_cylinder_fillet_s_loop_is_refused_as_not_planar",
        "a_not_planar_refusal_keeps_its_construction_failure",
    ] {
        case(cs, t(name), || {
            let (b, f) = converted("box_with_large_fillet")?;
            let r = defeat(&b, &f, &[(&[6], Rebuild::PlanarCap)], &Stop::new())?;
            Ok(judge_kept(r, &[], &Want::refuses()))
        });
    }
    // an extension by nothing: the fillet's neighbours may not grow, so the gap stays (the pin
    // refuses it as the extension's, `ExtensionRefused`)
    case(
        cs,
        t("an_extension_by_nothing_is_refused_as_the_extension_s"),
        || {
            let (b, f) = converted("box_with_large_fillet")?;
            let fs = [Feature::extended(vec![picked_face(&f, 6)?]).within(Length::from_mm(0.0))];
            let r = defeat_features(&b, &fs, &Stop::new());
            Ok(judge_kept(r, &[], &Want::refuses()))
        },
    );
    // the identity radius is SMLib's vertex tolerance: no scx counterpart
    for (name, why, pin) in [
        (
            "an_extension_within_the_loop_s_tolerance_is_refused_naming_the_identity_radius",
            "base_extension_distance_option",
            "refuses_ExtensionWithinTolerance",
        ),
        (
            "the_identity_radius_brackets_where_the_patch_starts_to_build",
            "base_extension_distance_option",
            "refuses_below_builds_above_the_identity_radius",
        ),
    ] {
        executive(cs, t(name), "box_with_large_fillet", &[6], why, pin);
    }
    // two fillets as two features: one comes off, the other is kept with its refusal
    case(cs, t("a_kept_feature_names_its_limit"), || {
        let (b, f) = converted("cyl_on_box_w_fillet")?;
        let extend = Rebuild::Extend;
        let r = defeat(&b, &f, &[(&[3], extend), (&[8], extend)], &Stop::new())?;
        let kept = match &r {
            Ok((_, k)) if k.len() == 1 => k.clone(),
            _ => vec![0],
        };
        Ok(judge_kept(
            r,
            &kept,
            &Want::default().note("one_feature_kept"),
        ))
    });
    // the bottom round off, as an open band round the corner round: the base the pin's test
    // certifies, held to its model's volume; the pin's feature B-rep has no scx counterpart
    case(
        cs,
        t("a_fillet_ending_on_a_tangent_fillet_comes_off_to_the_rolling_ball_body"),
        || {
            let (b, f) = converted("fillet1019")?;
            let gone = [picked_face(&f, 3)?];
            let want = Want::vol(fillet1019().without_bottom).faces(8);
            Ok(judge(delete(&b, &gone), &want))
        },
    );
    // the top round off: the base the pin's test certifies, held to its model's volume
    // (`expected(..).without_top`); the pin's feature B-rep has no scx counterpart
    case(
        cs,
        t("a_top_fillet_ending_on_a_tangent_fillet_comes_off_to_the_rolling_ball_body"),
        || {
            let (b, f) = converted("fillet1019")?;
            let gone = [picked_face(&f, 8)?];
            let want = Want::vol(fillet1019().without_top).faces(8);
            Ok(judge(delete(&b, &gone), &want))
        },
    );
    // one feature per fillet: only the bottom round makes one (the others touch it), so the
    // base is the bottom round's
    case(
        cs,
        t("a_feature_per_fillet_of_fillet1019_takes_off_the_bottom_fillet"),
        || {
            let (b, f) = converted("fillet1019")?;
            let gone = [picked_face(&f, 3)?];
            let want = Want::vol(fillet1019().without_bottom).faces(8);
            Ok(judge(delete(&b, &gone), &want))
        },
    );
    // the three rounds as one feature leave the plain frustum: `4 (W^3 - top^3) / (3 t)` with
    // `W = 25.4`, the top's half width 23.177787946441534 and `t = (W - top) / 25.4`
    case(
        cs,
        t("the_three_rounds_of_fillet1019_as_one_feature_leave_the_frustum"),
        || {
            let (b, f) = converted("fillet1019")?;
            let gone: Vec<FaceId> = [3, 6, 8]
                .iter()
                .map(|&i| picked_face(&f, i))
                .collect::<R<_>>()?;
            let (w, top) = (25.4_f64, 23.177_787_946_441_534_f64);
            let tan = (w - top) / 25.4;
            let frustum = 4.0 * (w * w * w - top * top * top) / (3.0 * tan);
            Ok(judge(delete(&b, &gone), &Want::vol(frustum).faces(6)))
        },
    );
}

/// A part's round faces of radius 1 near the plane `z`: the faces whose boxes span at most one
/// diameter in z and end at or reach `z`.
/// The sleeve's blocked groove as the pin picks it (`a_sleeve_blocks_one_groove_and_the_other_still_comes_off`):
/// the faces in the band `7.5 < z < 12.5` with a vertex nearer the axis than 4.25, the floor at
/// r = 4 and its two walls. The lip's r = 4.5 bore lies in the band too but is not picked: its
/// planes stay faces apart from the groove, the faces the healed r = 5 wall cuts.
fn sleeve_groove(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |lo, hi| lo[2] > 7.5 && hi[2] < 12.5)
        .into_iter()
        .filter(|&f| {
            b.face(f)
                .unwrap()
                .uses()
                .any(|u| u.start().point().x.hypot(u.start().point().y) < 4.25)
        })
        .collect()
}

fn round_faces(b: &Brep, z: f64) -> Vec<FaceId> {
    faces_where(b, |lo, hi| {
        hi[2] - lo[2] > 0.05 && hi[2] - lo[2] <= 2.0 && lo[2] >= z - 1.0 - SLACK && hi[2] <= z + 1.5
    })
}

fn ring_round(b: &Brep, r: f64, z: f64) -> R<Brep> {
    let e = edges_where(b, |p| {
        p.iter()
            .all(|q| near(q.z, z) && ((q.x.hypot(q.y)) - r).abs() < 1e-7)
    });
    round(b, &e, 1.0)
}

fn removal_cases(cs: &mut Vec<Case>) {
    run(
        cs,
        id(F, "removing_a_four_sided_round_leaves_a_clean_brep", ""),
        Want::vol(8000.0).faces(6),
        || {
            let b = bx([0.0; 3], [20.0; 3]);
            let e = edges_where(&b, |p| p.iter().all(|q| near(q.y, 0.0) && near(q.z, 20.0)));
            let r = round(&b, &e, 2.0)?;
            let g = picked(
                faces_in(&r, [-1.0, 0.0, 18.0], [21.0, 2.0, 20.0]),
                1,
                "round",
            )?;
            Ok((r, g))
        },
    );
    // The split-ring cases: a round r1 on the rim circle, then removed.
    let cap = |cz: f64, bottom: f64| -> R<Brep> {
        let s = ball([0.0, 0.0, cz], 5.0);
        let clip = bx([-6.0, -6.0, bottom], [12.0, 12.0, 6.0]);
        op(&s, &clip, BooleanOp::Intersect)
    };
    let ring = |b: Brep, r: f64, z: f64| -> R<(Brep, Vec<FaceId>)> {
        let rounded = ring_round(&b, r, z)?;
        let g = round_faces(&rounded, z);
        if g.is_empty() {
            return Err(Out::Unsupported("input_no_round_faces".to_owned()));
        }
        Ok((rounded, g))
    };
    run(
        cs,
        id(F, "removes_a_split_toroidal_round_from_a_hemisphere", ""),
        Want::vol(250.0 * PI / 3.0).area(75.0 * PI),
        move || ring(cap(0.0, 0.0)?, 5.0, 0.0),
    );
    run(
        cs,
        id(
            F,
            "removes_a_concave_split_round_from_a_ball_on_a_plate",
            "",
        ),
        Want::vol(464.0 * PI / 3.0).area(176.0 * PI),
        move || {
            let b = union(
                &cyl([0.0, 0.0, -2.0], 8.0, 2.0),
                &ball([0.0, 0.0, 1.0], 3.0),
            )?;
            ring(b, 8.0_f64.sqrt(), 0.0)
        },
    );
    run(
        cs,
        id(
            F,
            "removes_the_round_between_a_post_and_a_turned_spherical_cap",
            "",
        ),
        Want::vol(340.0 * PI / 3.0).area(84.0 * PI).note("unturned"),
        move || {
            let b = union(&cyl([0.0; 3], 4.0, 6.0), &cap(3.0, 6.0)?)?;
            ring(b, 4.0, 6.0)
        },
    );
    run(
        cs,
        id(F, "removes_the_round_between_two_turned_frustums", ""),
        Want::vol(352.0 * PI / 3.0)
            .area((48.0 + 16.0 * 5.0_f64.sqrt()) * PI)
            .note("unturned"),
        move || {
            let cone = |z: f64, r: [f64; 2]| {
                scx_make::cone(
                    &world([0.0, 0.0, z]),
                    r.map(mm),
                    mm(4.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .map(|m| m.body)
                .map_err(|e| unsup("cone", e))
            };
            let b = union(&cone(0.0, [3.0, 5.0])?, &cone(4.0, [5.0, 2.0])?)?;
            ring(b, 5.0, 4.0)
        },
    );
    run(
        cs,
        id(
            F,
            "removes_the_round_between_a_post_and_a_turned_frustum",
            "",
        ),
        Want::vol(202.0 * PI).area(124.0 * PI).note("unturned"),
        move || {
            let c = scx_make::cone(
                &world([0.0, 0.0, 6.0]),
                [mm(5.0), mm(2.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .map(|m| m.body)
            .map_err(|e| unsup("cone", e))?;
            ring(union(&cyl([0.0; 3], 5.0, 6.0), &c)?, 5.0, 6.0)
        },
    );
    // The rounded block: vertical edges r3, then the top rim r1.
    let rounded_block = || -> R<Brep> {
        let b = bx([0.0; 3], [20.0, 12.0, 8.0]);
        let v = edges_where(&b, |p| (p[0].z - p[2].z).abs() > 7.9);
        let b = round(&b, &v, 3.0)?;
        let top = edges_where(&b, |p| p.iter().all(|q| near(q.z, 8.0)));
        round(&b, &top, 1.0)
    };
    run(
        cs,
        id(
            F,
            "removes_the_eight_top_rim_rounds_and_keeps_all_four_upright_rounds",
            "",
        ),
        Want::vol(8.0 * (204.0 + 9.0 * PI)).area(728.0 + 66.0 * PI),
        move || {
            let b = rounded_block()?;
            let g = picked(round_faces(&b, 8.0), 8, "rim_rounds")?;
            Ok((b, g))
        },
    );
    run(
        cs,
        id(
            F,
            "removes_an_open_chain_between_two_ends_on_a_section_plane",
            "",
        ),
        Want::vol(4.0 * (204.0 + 9.0 * PI)).area(524.0 + 33.0 * PI),
        move || {
            let b = rounded_block()?;
            let half = bx([-1.0, -1.0, -1.0], [22.0, 7.0, 10.0]);
            let cut = op(&b, &half, BooleanOp::Intersect)?;
            let g = picked(round_faces(&cut, 8.0), 5, "rim_rounds")?;
            Ok((cut, g))
        },
    );
    for (step, kind) in [("empty", 0), ("seven_of_eight", 1), ("repeated", 2)] {
        case(
            cs,
            id(
                F,
                "incomplete_and_repeated_selections_leave_the_rounded_block_intact",
                step,
            ),
            move || {
                let b = rounded_block()?;
                let rim = picked(round_faces(&b, 8.0), 8, "rim_rounds")?;
                let sel: Vec<FaceId> = match kind {
                    0 => vec![],
                    1 => rim[..7].to_vec(),
                    _ => {
                        let mut v = rim.clone();
                        v.push(rim[0]);
                        v
                    }
                };
                // The pin's assertion: an error and the block intact.
                Ok(judge(delete(&b, &sel), &Want::refuses()))
            },
        );
    }
    for (t, why) in [
        (
            "both_sides_of_a_sharp_rail_keep_the_tighter_source_tolerance",
            "edge_tolerance_bookkeeping",
        ),
        (
            "a_sharp_rail_trim_without_a_certificate_restores_the_original_rails",
            "rail_trim_certificate_internal",
        ),
        (
            "a_valid_tolerance_on_one_round_cannot_mask_an_invalid_neighbour",
            "check_level_tolerance_internal",
        ),
        (
            "observers_see_only_committed_fillet_removals",
            "pin_observer_api_no_scx_counterpart",
        ),
    ] {
        skip(cs, id(F, t, ""), why);
    }
}

fn extrusion_cases(cs: &mut Vec<Case>) {
    let x = |name: &'static str| id(X, name, "");
    skip(
        cs,
        x("an_extension_by_whole_mirrors_has_no_sliver_span"),
        "surface_extension_by_mirrors_no_scx_entry",
    );
    // The three features off (the pin's sets: the hole, face 10; the square pocket, faces 6 to 9;
    // the corner notch, face 4): the pin's `do_defeature` builds one closed solid whose volume
    // it encloses in `[788.915423604000, 788.915424579396]`, each feature filled to its
    // neighbours (hole 40 pi, pocket 40, notch 10 pi, on the base's 591.8358). The pin leaves
    // each patch as faces of its own (13); scx gives the extended neighbours the filled ground,
    // so the same solid has 5 faces (the ends and the three walls).
    case(
        cs,
        x("the_extrusion_defeatures_to_the_same_solid_at_any_reach"),
        || {
            let (b, f) = converted("defeature_extrusion")?;
            let gone: Vec<FaceId> = [10, 6, 7, 8, 9, 4]
                .iter()
                .map(|&i| picked_face(&f, i))
                .collect::<R<_>>()?;
            let mid = 0.5 * (788.915_423_604_000_2 + 788.915_424_579_396);
            Ok(judge(delete(&b, &gone), &Want::vol(mid).faces(5)))
        },
    );
    // Planar caps: the hole's and the pocket's rims are hole loops of the ends, capped by their
    // planes; the notch's cycle runs over both ends and the two walls, off every plane, so the
    // notch is kept. The pin encloses the body's volume in `[757.499_497_550_496_5,
    // 757.499_497_564_175]`: the extrusion's 788.915424 less the notch's 10 pi.
    case(
        cs,
        x("a_feature_whose_cap_cannot_be_built_is_kept_and_named"),
        || {
            let (b, f) = converted("defeature_extrusion")?;
            let cap = Rebuild::PlanarCap;
            let features: [(&[usize], Rebuild); 3] =
                [(&[10], cap), (&[6, 7, 8, 9], cap), (&[4], cap)];
            let r = defeat(&b, &f, &features, &Stop::new())?;
            let mid = 0.5 * (757.499_497_550_496_5 + 757.499_497_564_175);
            Ok(judge_kept(r, &[2], &Want::vol(mid)))
        },
    );
    // the stop flag set before the call: it stops, and the input is read only
    case(cs, x("a_cancelled_defeature_leaves_the_base"), || {
        let (b, f) = converted("defeature_extrusion")?;
        let stop = Stop::new();
        stop.set();
        let extend = Rebuild::Extend;
        let features: [(&[usize], Rebuild); 3] =
            [(&[10], extend), (&[6, 7, 8, 9], extend), (&[4], extend)];
        Ok(match defeat(&b, &f, &features, &stop)? {
            Err(LocalError::Stopped) => Out::MatchPin("stopped".to_owned()),
            Err(e) => Out::Differs(format!("error_{}", err_name(&e))),
            Ok(_) => Out::Differs("built_where_the_pin_stops".to_owned()),
        })
    });
    executive(
        cs,
        x("a_feature_that_cannot_be_partitioned_refuses_the_call_and_leaves_the_base"),
        "defeature_extrusion",
        &[10, 6, 7, 8, 9, 4],
        "feature_partition_check",
        "refuses_the_call_base_unchanged",
    );
}

/// The ring fillets of `fork_52bfef0_ring_fillet_removal.rs`: one round on a closed rim,
/// deleted back to the sharp rim.
fn ring_cases(cs: &mut Vec<Case>) {
    // The plate 60 x 40 x 10 with the boss r 10, 10 high, at (30, 20); its foot rounded r 2.
    run(
        cs,
        id(G, "ring_fillet_is_removed_to_the_sharp_edge", ""),
        Want::vol(24000.0 + 1000.0 * PI).faces(8),
        || {
            let b = union(
                &bx([0.0; 3], [60.0, 40.0, 10.0]),
                &cyl([30.0, 20.0, 10.0], 10.0, 10.0),
            )?;
            let foot = edges_where(&b, |p| {
                p.iter().all(|q| {
                    near(q.z, 10.0) && ((q.x - 30.0).hypot(q.y - 20.0) - 10.0).abs() < 1e-7
                })
            });
            let r = round(&b, &foot, 2.0)?;
            let g = picked(
                faces_where(&r, |lo, hi| {
                    lo[2] >= 10.0 - SLACK && hi[2] <= 12.0 + SLACK && hi[2] - lo[2] > 1.0
                }),
                1,
                "round",
            )?;
            Ok((r, g))
        },
    );
    // The post r 4, 6 high, under the cap of the ball r 5 at z 3 above z 6: 96 pi + 52 pi / 3.
    run(
        cs,
        id(G, "ring_fillet_is_removed_beside_a_spherical_seam", ""),
        Want::vol(340.0 * PI / 3.0),
        || {
            let cap = op(
                &ball([0.0, 0.0, 3.0], 5.0),
                &bx([-6.0, -6.0, 6.0], [12.0, 12.0, 3.0]),
                BooleanOp::Intersect,
            )?;
            let b = union(&cyl([0.0; 3], 4.0, 6.0), &cap)?;
            let rim = edges_where(&b, |p| {
                p.iter()
                    .all(|q| near(q.z, 6.0) && (q.x.hypot(q.y) - 4.0).abs() < 1e-7)
            });
            let r = round(&b, &rim, 1.0)?;
            let g = picked(round_faces(&r, 6.0), 1, "round")?;
            Ok((r, g))
        },
    );
    skip(
        cs,
        id(G, "ring_fillet_is_removed_on_a_body_its_caller_names", ""),
        "caller_naming_scheme",
    );
    // The upper half of the torus R 6, r 2, its outer rim on z = 0 rounded r 0.5: half the
    // tube's area round a circle of radius 6, 24 pi^2.
    run(
        cs,
        id(G, "ring_fillet_is_removed_beside_a_toroidal_seam", ""),
        Want::vol(24.0 * PI * PI).faces(2),
        || {
            let t = scx_make::torus(
                &world([0.0; 3]),
                mm(6.0),
                mm(2.0),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .map_err(|e| unsup("torus", e))?
            .body;
            let half = op(
                &t,
                &bx([-9.0, -9.0, 0.0], [18.0, 18.0, 3.0]),
                BooleanOp::Intersect,
            )?;
            let rim = edges_where(&half, |p| {
                p.iter()
                    .all(|q| near(q.z, 0.0) && (q.x.hypot(q.y) - 8.0).abs() < 1e-7)
            });
            let r = round(&half, &rim, 0.5)?;
            let g = picked(
                faces_where(&r, |lo, hi| {
                    lo[2] >= -SLACK && hi[2] <= 1.0 && hi[2] - lo[2] > 0.1 && hi[0] > 7.0
                }),
                1,
                "round",
            )?;
            Ok((r, g))
        },
    );
}

/// `hang52_defeature_trace_budget.rs`: its face is the pin's 15th by list order and its
/// expected counts are the pin's own (an ignored failed intersection), not a truth.
fn hang_cases(cs: &mut Vec<Case>) {
    skip(
        cs,
        id(
            "hang52_defeature_trace_budget.rs",
            "defeature_of_a_filleted_box_face_returns_the_same_body",
            "",
        ),
        "face_by_pin_list_order",
    );
}

/// `defeature_glue_failure_goes_on.rs`: face 2 of `fillet1019` (by the pin's face list, as
/// `issue_3218_defeature_limits.rs` picks). The pin's merge goes on past a failing glue to a
/// patch that leaves lamina edges off the loop, so the hole would stay open and the call is
/// refused (WR-656).
fn glue_cases(cs: &mut Vec<Case>) {
    case(
        cs,
        id(
            "defeature_glue_failure_goes_on.rs",
            "defeature_goes_on_past_a_failing_glue",
            "",
        ),
        || {
            let (b, f) = converted("fillet1019")?;
            let gone = [picked_face(&f, 2)?];
            Ok(judge(delete(&b, &gone), &Want::refuses()))
        },
    );
}

/// `wr605_ring_fillet_fixtures.rs`: the ring fillets of the upstream fixtures, converted once
/// with the pin (`defillet`, `nurb_fillet`), face by the pin's face list.
fn fixture_cases(cs: &mut Vec<Case>) {
    // The cube [0, 2]^3 and the boss r 1/2 up to z 3, its root's round off: 8 + pi/4.
    case(
        cs,
        id(W, "defillet_ring_fillet_removal_leaves_cube_and_boss", ""),
        || {
            let (b, f) = converted("defillet")?;
            let gone = [picked_face(&f, 8)?];
            Ok(judge(
                delete(&b, &gone),
                &Want::vol(8.0 + PI / 4.0).faces(b.faces().len() - 1),
            ))
        },
    );
    // A B-spline round r 1/5 between a B-spline extrusion's wall and z = 0, round a closed
    // profile, with no closed form. The pin's test asks one face fewer, one solid, and a volume
    // strictly below the input's; it took about 0.17 away.
    case(
        cs,
        id(W, "nurb_fillet_ring_fillet_removal_takes_material_away", ""),
        || {
            let (b, f) = converted("nurb_fillet")?;
            let before = volume(&b).map_err(|e| unsup("volume_before", e))?;
            let gone = [picked_face(&f, 18)?];
            let n = b.faces().len() - 1;
            let r = delete(&b, &gone);
            if let Ok(done) = &r {
                match volume(done) {
                    Ok(after) if after < before => {}
                    Ok(after) => {
                        return Ok(Out::Differs(format!(
                            "volume_not_below_{:.6}_got_{:.6}",
                            before, after
                        )));
                    }
                    Err(e) => return Ok(Out::Differs(format!("volume_{e}").replace(' ', "_"))),
                }
            }
            Ok(judge(
                r,
                &Want::default().faces(n).note("volume_below_the_input_s"),
            ))
        },
    );
}

// ---------------------------------------------------------------------------------------
// The pin's feature executive golden fixtures (blend-misc9 slice 2)

/// Where the pin's `blend.feature_executive` golden scripts and its outcomes were written once
/// (`scx-pin-record`'s `feature_executive_record` example).
const FE_PIN: &str = "feature_executive_pin.json";

/// The pin's `blend.feature_executive` golden scripts (its `solidcore/fixtures`, 149 on SMLib
/// solids), each run once by the pin and written with its outcome to [`FE_PIN`], replayed
/// through [`scx_local::defeature`]: the base's volume after the call against the pin's
/// (`match-pin`), a refusal where the pin's `do_defeature` fails (`refused-by-name`), and the
/// kept features against the pin's. One rebuild for every loop is what scx has (rows
/// `add_feature*`, ruled 12-05): a script with per-loop types is not replayed, owed by
/// PF1184; so are scripts that put attributes on the solid first.
fn executive_fixture_cases(cs: &mut Vec<Case>) {
    let path = format!(
        "{}/tests/data/defeature-inputs/{FE_PIN}",
        env!("CARGO_MANIFEST_DIR")
    );
    let Ok(text) = std::fs::read_to_string(&path) else {
        case(cs, "feature_executive::input".to_owned(), || {
            Ok(Out::Unsupported(
                "input_feature_executive_pin_json".to_owned(),
            ))
        });
        return;
    };
    let Ok(j) = serde_json::from_str::<serde_json::Value>(&text) else {
        case(cs, "feature_executive::input".to_owned(), || {
            Ok(Out::Unsupported(
                "input_feature_executive_pin_json_parse".to_owned(),
            ))
        });
        return;
    };
    for c in j["cases"].as_array().into_iter().flatten() {
        let fixture = c["fixture"]
            .as_str()
            .unwrap_or("")
            .trim_end_matches(".json");
        let name = c["name"].as_str().unwrap_or("");
        let c = c.clone();
        case(
            cs,
            format!("feature_executive/{fixture}::{name}"),
            move || executive_fixture(&c),
        );
    }
}

/// How a golden script's features are asked of scx, from its rebuild pair (the pin's
/// `RebuildBrepType`: 0 None, 1 PlanarCap, 2 ExtendSurface, 3 FromOther).
fn fe_rebuild(base: u64, feat: u64) -> Option<(Rebuild, FeatureBody)> {
    let base = match base {
        0 => Rebuild::None,
        1 => Rebuild::PlanarCap,
        2 => Rebuild::Extend,
        3 => Rebuild::FromFeature,
        _ => return None,
    };
    match (base, feat) {
        // the feature's body from the base's patch, or capped by the same planes
        (_, 3) | (Rebuild::PlanarCap, 1) => Some((base, FeatureBody::FromBase)),
        // the feature's body left open
        (_, 0) => Some((base, FeatureBody::Open)),
        // the feature's own surfaces extended (ext_surface_rebuild on the feature B-rep)
        (_, 2) => Some((base, FeatureBody::Extended)),
        // the feature capped by its own planes under another base patch
        (_, 1) => Some((base, FeatureBody::Capped)),
        _ => None,
    }
}

fn fe_list(v: &serde_json::Value, key: &str) -> Vec<usize> {
    v[key]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x.as_u64().and_then(|x| usize::try_from(x).ok()))
        .collect()
}

fn fe_u(v: &serde_json::Value, key: &str, default: u64) -> u64 {
    v[key].as_u64().unwrap_or(default)
}

/// Golden scripts the pin builds and scx refuses on purpose (ruled 12-05), each with its
/// docs/12 slug: taking every face off leaves no neighbour to close the gap; the pin returns
/// an empty base, scx refuses `EveryFace`. A feature of no loops (`empty_loops_defillet`) is
/// every face reached from its face, the whole body, the same way.
const FE_ON_PURPOSE: &[(&str, &str)] = &[
    ("all_faces_defillet", "pin-every-face-empty-base"),
    ("all_faces_filleted_box", "pin-every-face-empty-base"),
    ("empty_edges_defillet", "pin-every-face-empty-base"),
    ("empty_loops_defillet", "pin-every-face-empty-base"),
];

/// Golden scripts the pin refuses where scx builds, with the true base volume, on the
/// 10 x 10 x 10 box with an r = 8 round (`box_with_large_fillet`):
/// - the round taken off with the pin's extension distance 0 or 0.001 (it refuses 0 as not
///   positive and 0.001 as within its identity radius): the cube, 1000. The distance only
///   sizes the pin's temporary surface extension while it builds the patch, so the replay
///   drops it (ruling 12-05, revised);
/// - the 2 mm flat beside the round (top or side) taken off, closed by the round's cylinder
///   running on to the far plane: 10 (20 + F(8) - F(-2)) with
///   F(u) = (u sqrt(64 - u^2) + 64 asin(u / 8)) / 2 (the pin: TangentNeighbours, NotEnclosed
///   by 20).
///
/// `extended_surface_9_Platte` (`bug:inside-out-void-shells-counted-as-material`): the pin's
/// base less the four voids it counted as material instead of taking off, `8 pi 2.1^2 18`
/// (each void is a cylinder of radius 2.1 and length 18): the opened input's certified volume
/// plus the pin's feature volume, which holds no void, gives the same to 1e-9. Its `feat_rb0`
/// and `feat_rb2` variants change only how the feature body is rebuilt, so their base has the
/// same truth.
const FE_TRUTH: &[(&str, f64)] = &[
    ("extended_surface_9_Platte", 1_335_386.464_174_251),
    ("extended_surface_9_Platte_feat_rb0", 1_335_386.464_174_251),
    ("extended_surface_9_Platte_feat_rb2", 1_335_386.464_174_251),
    ("ext_dist_0.0_box_with_large_fillet", 1000.0),
    ("ext_dist_0.001_box_with_large_fillet", 1000.0),
    ("single_face_box_with_large_fillet_1", 860.972_173_143_980_4),
    ("single_face_box_with_large_fillet_3", 860.972_173_143_980_4),
];

/// Golden scripts whose feature bodies the pin records at a wrong volume while its base is
/// right, with the truth (`bug:fillet1019-feature-body-volume-low`, [`fillet1019`]):
/// `fillet_group_fillet1019_rb23`, the frustum less the body; `single_face_fillet1019_8`, the
/// body with its top round off less the body.
fn fe_feature_truth(name: &str) -> Option<serde_json::Value> {
    match name {
        "fillet_group_fillet1019_rb23" => {
            let f = fillet1019();
            Some(serde_json::json!([f.frustum - f.body]))
        }
        "single_face_fillet1019_8" => {
            let f = fillet1019();
            Some(serde_json::json!([f.without_top - f.body]))
        }
        _ => None,
    }
}

/// One golden script ([`executive_fixture_cases`]), with the ruled differences
/// ([`FE_ON_PURPOSE`], [`FE_TRUTH`], [`fe_feature_truth`]).
fn executive_fixture(c: &serde_json::Value) -> R<Out> {
    let name = c["name"].as_str().unwrap_or("");
    let out = executive_fixture_run(c, FE_TRUTH.iter().find(|t| t.0 == name).map(|t| t.1))?;
    let Some((_, slug)) = FE_ON_PURPOSE.iter().find(|p| p.0 == name) else {
        return Ok(out);
    };
    Ok(match out {
        Out::Differs(w) if w.starts_with("refused_") => {
            Out::OnPurpose(format!("{slug}_{}", &w["refused_".len()..]))
        }
        o => o,
    })
}

fn executive_fixture_run(c: &serde_json::Value, truth: Option<f64>) -> R<Out> {
    let pin = &c["pin"];
    if let Some(why) = pin["skipped"].as_str() {
        return Ok(Out::Unsupported(format!(
            "not-replayed-{}",
            why.replace(' ', "_")
        )));
    }
    let inputs = &c["inputs"];
    // the ops: rebuild types set before the call apply to every feature and loop; a restore
    // after the call puts back what the call kept, which scx never took off. The extension
    // distances are dropped: the pin's sizes the surfaces it extends to build a patch
    // (`extension_distance`), not how far the result may grow; `Feature::within` is a limit
    // on the result the pin has no counterpart of
    let ops: Vec<&serde_json::Value> = inputs["ops"].as_array().into_iter().flatten().collect();
    let calls = ops.iter().filter(|o| o["op"] == "defeature").count();
    // A later call after one that took every feature off, all of them succeeding, leaves the
    // pin's base as the first call left it: `take_off` skips a feature whose base already
    // carries its cut, and `restore_features` puts back only features kept. Such a script is
    // replayed as its first call, with the setters before it, and judged against the base the
    // pin recorded at the end (which checks that reading of the later calls).
    let pin_ops: Vec<&serde_json::Value> = pin["ops"].as_array().into_iter().flatten().collect();
    let first_took_all = pin_ops.iter().all(|p| p["error"].is_null())
        && pin_ops
            .iter()
            .filter(|p| p["op"] == "defeature")
            .all(|p| p["kept"].as_u64() == Some(0));
    if calls == 0 || (calls > 1 && !first_took_all) {
        return Ok(Out::Unsupported(format!(
            "not-replayed-{calls}_defeature_calls"
        )));
    }
    let first = ops.iter().position(|o| o["op"] == "defeature").unwrap_or(0);
    let ops: Vec<&serde_json::Value> = ops.into_iter().take(first + 1).collect();
    let mut set_base = None;
    let mut set_feat = None;
    for o in &ops {
        match o["op"].as_str().unwrap_or("") {
            "set_base_rb" => set_base = o["t"].as_u64(),
            "set_feature_rb" => set_feat = o["t"].as_u64(),
            _ => {}
        }
    }
    // The pin's `add_feature` declines a feature whose faces another feature already holds
    // (`collect_faces` finds no partition) and goes on with the rest: its call, outcome and
    // `feature_volumes` are those of the features it made, so those are what scx is asked.
    let made: Vec<bool> = pin["made"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|m| m.as_bool() == Some(true))
        .collect();
    let feats: Vec<&serde_json::Value> = inputs["features"]
        .as_array()
        .into_iter()
        .flatten()
        .enumerate()
        .filter(|&(i, _)| made.get(i).copied().unwrap_or(false))
        .map(|(_, f)| f)
        .collect();
    if feats.is_empty() {
        return Ok(Out::Unsupported(
            "not-replayed-the_pin_makes_no_feature_of_an_add".to_owned(),
        ));
    }
    let (b, faces, edges) = converted_with_edges(c["input"].as_str().unwrap_or(""))?;
    let mut fs = Vec::with_capacity(feats.len());
    for f in &feats {
        let kind = f["kind"].as_str().unwrap_or("faces");
        let pairs: Vec<(u64, u64)> = if kind == "loops" {
            f["loops"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|l| (fe_u(l, "base_rb", 0), fe_u(l, "feat_rb", 0)))
                .collect()
        } else {
            vec![(fe_u(f, "base_rb", 2), fe_u(f, "feat_rb", 3))]
        };
        let pairs: Vec<(u64, u64)> = pairs
            .into_iter()
            .map(|(b0, f0)| (set_base.unwrap_or(b0), set_feat.unwrap_or(f0)))
            .collect();
        // A feature of no loops (the pin's `add_feature_with_loops` with none) is every face
        // reached from its face: the whole body, with no patch to build.
        let (b0, f0) = match pairs.first() {
            Some(&p) => p,
            None => (set_base.unwrap_or(0), set_feat.unwrap_or(0)),
        };
        if pairs.iter().any(|&p| p != (b0, f0)) {
            return Ok(Out::Unsupported(
                "not-replayed-per_loop_rebuild_types_owed_PF1184".to_owned(),
            ));
        }
        let Some((rebuild, body)) = fe_rebuild(b0, f0) else {
            return Ok(Out::Unsupported(format!(
                "not-replayed-rebuild_{b0}_{f0}_owed_PF1184"
            )));
        };
        let feature = if kind == "faces" {
            let ix = fe_list(f, "faces");
            let gone = ix
                .iter()
                .map(|&i| picked_face(&faces, i))
                .collect::<R<_>>()?;
            Feature {
                faces: gone,
                rebuild,
                reach: None,
                body,
                loops: Vec::new(),
            }
        } else {
            let ix: Vec<usize> = if kind == "loops" {
                f["loops"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .flat_map(|l| fe_list(l, "edges"))
                    .collect()
            } else {
                fe_list(f, "edges")
            };
            let loop_edges = ix
                .iter()
                .map(|&i| {
                    edges.get(i).copied().ok_or_else(|| {
                        Out::Unsupported(format!("input_edge_{i}_of_{}", edges.len()))
                    })
                })
                .collect::<R<Vec<_>>>()?;
            let seed = picked_face(&faces, usize::try_from(fe_u(f, "face", 0)).unwrap_or(0))?;
            match Feature::bounded_by(&b, seed, &loop_edges, rebuild) {
                Ok(f) => Feature { body, ..f },
                Err(e) => return Ok(Out::Differs(format!("bounded_by_{}", err_name(&e)))),
            }
        };
        fs.push(feature);
    }
    // the pin records the calls, not the setters: its outcomes pair with the other ops
    let call = ops
        .iter()
        .filter(|o| !o["op"].as_str().unwrap_or("").starts_with("set_"))
        .zip(pin["ops"].as_array().into_iter().flatten())
        .find(|(o, _)| o["op"] == "defeature")
        .map(|(_, p)| p);
    let refuses = call.is_some_and(|p| !p["error"].is_null());
    let kept = call.and_then(|p| p["kept"].as_u64()).unwrap_or(0);
    let r = defeat_features(&b, &fs, &Stop::new());
    if let Ok((_, scx_kept)) = &r
        && !refuses
        && scx_kept.len() as u64 != kept
    {
        return Ok(Out::Differs(format!("kept_{}_not_{kept}", scx_kept.len())));
    }
    let open = fs.iter().filter(|f| f.rebuild == Rebuild::None).count();
    if open != 0 && open != fs.len() {
        return Ok(Out::Unsupported(
            "not-replayed-open_and_closed_features".to_owned(),
        ));
    }
    let want = if let Some(v) = truth {
        // the truth's volume, and whether the pin's call refused (a refusal both share)
        Want {
            refuses,
            ..Want::vol(v).note("truth_volume")
        }
    } else if refuses {
        Want::refuses()
    } else if open != 0 {
        // The pin gives an open body a volume of 0: scx's is a sheet, less the features' faces.
        if pin["base_volume"].as_f64() != Some(0.0) {
            return Ok(Out::Differs("open_base_with_pin_volume".to_owned()));
        }
        Want {
            faces: Some(b.faces().len() - fs.iter().map(|f| f.faces.len()).sum::<usize>()),
            sheet: true,
            control: true,
            note: "pin_open_sheet",
            ..Want::default()
        }
    } else {
        let Some(v) = pin["base_volume"].as_f64() else {
            return Ok(Out::Unsupported("not-replayed-no_pin_volume".to_owned()));
        };
        Want {
            vol: Some(v),
            control: true,
            note: "pin_volume",
            ..Want::default()
        }
    };
    match judge(r.map(|(body, _)| body), &want) {
        Out::MatchPin(note) if truth.is_none() && kept == 0 => {
            let name = c["name"].as_str().unwrap_or("");
            Ok(Out::MatchPin(match fe_feature_truth(name) {
                Some(want) => format!("{note}+truth_features_{}", feature_volumes(&b, &fs, &want)),
                None => format!(
                    "{note}+features_{}",
                    feature_volumes(&b, &fs, &pin["feature_volumes"])
                ),
            }))
        }
        out => Ok(out),
    }
}

/// The pin's feature bodies (`into_feature_breps`, recorded as `feature_volumes`) against
/// scx's, as a note on a case whose base matches: each feature taken off in turn by
/// [`scx_local::separate`], its body the material the closure filled and the material it stood
/// out with. `match` when every recorded volume matches within [`REL`] (a feature the pin
/// recorded no volume for is not compared); otherwise the first feature that does not:
/// `unsupported_<i>_<cause>` where scx does not make its body (the Booleans `separate` runs),
/// `differ_<i>_<rel>` or `volume_<i>_<why>` where it does.
fn feature_volumes(b: &Brep, fs: &[Feature], pin: &serde_json::Value) -> String {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut body = b.clone();
    for (i, f) in fs.iter().enumerate() {
        let sep = match scx_local::separate(&body, f, &mut cx) {
            Ok(s) => s,
            Err(e) => return format!("unsupported_{i}_{}", err_name(&e)),
        };
        if let Some(want) = pin.get(i).and_then(serde_json::Value::as_f64) {
            let mut got = 0.0;
            for part in [&sep.filled, &sep.stood] {
                if part.faces().len() == 0 {
                    continue;
                }
                match volume(part) {
                    Ok(v) => got += v.abs(),
                    Err(e) => return format!("volume_{i}_{e}").replace(' ', "_"),
                }
            }
            let rel = (got - want).abs() / want.abs().max(1.0);
            if rel > REL {
                return format!("differ_{i}_{rel:.0e}");
            }
        }
        body = sep.base.body;
    }
    "match".to_owned()
}

fn all_cases() -> Vec<Case> {
    let mut cs = Vec::new();
    deleted_cases(&mut cs);
    limits_cases(&mut cs);
    removal_cases(&mut cs);
    extrusion_cases(&mut cs);
    ring_cases(&mut cs);
    hang_cases(&mut cs);
    glue_cases(&mut cs);
    fixture_cases(&mut cs);
    executive_fixture_cases(&mut cs);
    cs.sort_by(|a, b| a.id.cmp(&b.id));
    cs
}

fn guarded(f: &(dyn Fn() -> Out + Send + Sync)) -> Out {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(o) => o,
        Err(_) => Out::Differs("panic".to_owned()),
    }
}

#[test]
fn defeature_replay_count() {
    let only = std::env::var("SCX_DEFEATURE_REPLAY_ONLY").ok();
    let cs: Vec<Case> = all_cases()
        .into_iter()
        .filter(|c| only.as_deref().is_none_or(|f| c.id.contains(f)))
        .collect();
    let rows: Vec<(String, Out)> = std::thread::scope(|s| {
        let hs: Vec<_> = cs
            .iter()
            .map(|c| {
                std::thread::Builder::new()
                    .stack_size(64 << 20)
                    .spawn_scoped(s, || {
                        boundaries::enter("defeature", &c.id);
                        (c.id.clone(), guarded(&*c.run))
                    })
                    .unwrap()
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let text: String = rows
        .iter()
        .map(|(id, o)| format!("{id} {}\n", o.line()))
        .collect();
    let mut tally: BTreeMap<String, usize> = BTreeMap::new();
    for (_, o) in &rows {
        *tally
            .entry(o.line().split(' ').next().unwrap_or("").to_owned())
            .or_default() += 1;
    }
    println!("defeature replay: {} cases {tally:?}", rows.len());
    let settled = boundaries::settle("defeature");
    if only.is_some() {
        print!("{text}");
        return;
    }
    if std::env::var(BLESS).is_ok() {
        super::bless::write(COUNT_FILE, &text);
        return;
    }
    let was: BTreeMap<&str, &str> = COUNT.lines().filter_map(|l| l.split_once(' ')).collect();
    let mut bad = Vec::new();
    for (id, o) in &rows {
        let now = o.line();
        match was.get(id.as_str()) {
            None => bad.push(format!("{id}: not in the count file ({now})")),
            Some(w) if **w != now => bad.push(format!("{id}: was {w}, now {now}")),
            _ => {}
        }
    }
    for id in was.keys() {
        if !rows.iter().any(|(i, _)| i == id) {
            bad.push(format!("{id}: recorded but not run"));
        }
    }
    bad.extend(settled);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The pin's `blend.fillet_removal` goldens that #17292 moved from refused to built: each is a
/// 45 degree chamfer strip of the inset-cube fixtures (two edges 1.0 long along the faces it
/// joins, ends `0.2 sqrt 2`), taken off by the pin's chamfer removal. scx's Delete Face takes
/// each off by `delete_faces` (no chamfer classifier): one face fewer, a solid, and the
/// chamfer's prism `0.2 * 0.2 / 2 * 1.0` given back.
#[test]
fn inset_cube_chamfers_the_pin_now_removes_are_deleted() {
    let cases: [(&str, &[usize]); 4] = [
        ("fe-inset_cube_1x1fillet", &[4]),
        ("fe-inset_cube_1x2fillet", &[4, 5]),
        ("fe-inset_cube_1x3fillet", &[4, 5, 7]),
        ("fe-inset_cube_3x1fillet", &[5, 7, 8]),
    ];
    for (name, picks) in cases {
        let (b, faces) = converted(name).unwrap_or_else(|_| panic!("{name}: no input"));
        let before = volume(&b).unwrap();
        for &i in picks {
            let doc = Document::default();
            let done = scx_local::delete_faces(&b, &[faces[i]], &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{name} face{i}: {e:?}"));
            assert_eq!(
                done.body.faces().count(),
                b.faces().count() - 1,
                "{name} face{i}"
            );
            let class = scx_check::check(
                &done.body,
                &mut PlainCx::new().cx(&doc),
                scx_check::Scope::Import,
            )
            .unwrap()
            .class;
            assert_eq!(class, scx_check::Class::Solid, "{name} face{i}");
            let v = volume(&done.body).unwrap();
            assert!(
                (v - (before + 0.02)).abs() < 1e-9,
                "{name} face{i}: {v} {before}"
            );
        }
    }
}
