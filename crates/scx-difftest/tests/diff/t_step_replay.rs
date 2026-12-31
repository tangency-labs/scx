// Written for solidcorex. Apache-2.0.
//! The pin's STEP write-then-read tests (research 81 §58, row `PR7`) replayed through `scx_step`:
//! `solidcore-step/tests/write_signed_volume.rs`, `smlib/src/export/tests.rs`,
//! `solidcore-step/src/{topology_tests,assembly_tests}.rs` and `kernel/src/step_in/tests.rs`.
//!
//! **What a case is.** One pin test, or one labelled body of it (`<file>::<test>[#step]`). The
//! body the test writes is built in scx from its stated inputs (`scx_make`, `scx_boolean`,
//! `scx_blend`), written with `scx_step::write::write_bodies`, parsed again from the file's text,
//! imported, and judged: one built body per body written, no findings, a solid, a positive
//! volume equal to the closed form the test states (where it states one), the face and shell
//! counts the test states, and (always) the face and shell counts the body had before it was
//! written. The pin is not run and its numbers are never an expectation.
//!
//! **Classes.**
//! - `match-truth`: round trip holds and the volume meets the closed form (and the counts);
//! - `match-pin`: round trip holds and the test's counts hold; the test states no closed form;
//! - `refused-by-name`: scx refuses the input by a stable name where the pin's test expects an
//!   error (none are stated by this file's sources, the class stays for the shape);
//! - `differs`: scx built, wrote and read, and missed the truth, or wrote what it cannot read;
//! - `unsupported`: the body cannot be built here, the writer or reader names a missing piece,
//!   or the test's input is a record or file fragment scx has no entry for
//!   (`not-replayed-<piece>`).
//!
//! **The gate.** The test fails when any line differs from `step_replay_count.txt`.
//! `SCX_BLESS_STEP_REPLAY=1` rewrites it; `SCX_STEP_REPLAY_ONLY=text` runs the cases whose id
//! holds `text` and prints them.

#![allow(clippy::disallowed_methods)]

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, Turn};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, Child, Part, WriteOptions, write, write_bodies};
use scx_step::{ReadOptions, SolidOrSheet, import};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BLESS: &str = "SCX_BLESS_STEP_REPLAY";
const COUNT: &str = include_str!("step_replay_count.txt");
const COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/step_replay_count.txt"
);
const REL: f64 = 1e-6;

const W: &str = "write_signed_volume.rs";
const E: &str = "smlib/export/tests.rs";
const T: &str = "topology_tests.rs";
const A: &str = "assembly_tests.rs";
const S: &str = "kernel/step_in/tests.rs";

// ---------------------------------------------------------------------------------------
// Outcomes

#[derive(Clone, Debug, PartialEq)]
enum Out {
    MatchTruth(String),
    MatchPin(String),
    Differs(String),
    Unsupported(String),
}

impl Out {
    fn line(&self) -> String {
        let (c, w) = match self {
            Self::MatchTruth(w) => ("match-truth", w),
            Self::MatchPin(w) => ("match-pin", w),
            Self::Differs(w) => ("differs", w),
            Self::Unsupported(w) => ("unsupported", w),
        };
        format!("{c} {}", if w.is_empty() { "-" } else { w })
    }
}

type R<X> = Result<X, Out>;

/// The leading identifier of `s` after the first `key`.
fn after(s: &str, key: &str) -> String {
    s.find(key)
        .map(|i| &s[i + key.len()..])
        .unwrap_or(s)
        .chars()
        .take_while(|c| c.is_alphanumeric() || *c == '_')
        .collect()
}

fn unsup(what: &str, e: impl core::fmt::Debug) -> Out {
    let s = format!("{e:?}");
    let n: String = s
        .chars()
        .take_while(|c| c.is_alphanumeric() || *c == '_')
        .collect();
    Out::Unsupported(format!("input_{what}_{n}"))
}

/// What the test states.
#[derive(Clone, Copy, Default)]
struct Want {
    vol: Option<f64>,
    faces: Option<usize>,
    shells: Option<usize>,
}

fn vol(v: f64) -> Want {
    Want {
        vol: Some(v),
        ..Want::default()
    }
}

impl Want {
    fn faces(mut self, n: usize) -> Self {
        self.faces = Some(n);
        self
    }
    fn shells(mut self, n: usize) -> Self {
        self.shells = Some(n);
        self
    }
}

// ---------------------------------------------------------------------------------------
// Measuring and judging

fn volume(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(1e-10).map_err(|e| e.to_string())?;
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

fn with_cx<X>(f: impl FnOnce(&mut Cx<'_>) -> X) -> X {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The faces and the closed shells of a body: `Brep::shells` lists each closed shell once per
/// side (the region it bounds on either hand), so a solid's closed shells are half of them.
fn counts(b: &Brep) -> (usize, usize) {
    (b.faces().len(), b.shells().len() / 2)
}

/// Writes `bodies` as one part, reads the text back and judges what comes out against `want`
/// (the sum of the volumes) and against each body's own counts.
fn round_trip(bodies: &[(&str, &Brep)], want: &Want) -> Out {
    let parts: Vec<Body<'_>> = bodies
        .iter()
        .map(|(name, body)| Body::new(name, body))
        .collect();
    let written = with_cx(|cx| write_bodies("part", &parts, &WriteOptions::default(), cx));
    let w = match written {
        Ok(w) => w,
        Err(e) => {
            let s = format!("{e:?}");
            return Out::Unsupported(format!("write_{}", after(&s, "cause: ")));
        }
    };
    let ex = match scx_p21::parse(&w.into_parts().0.text) {
        Ok(p) => p.exchange,
        Err(_) => return Out::Differs("reparse".to_owned()),
    };
    let imp = match with_cx(|cx| import(&ex, &ReadOptions::default(), cx)) {
        Ok(i) => i,
        Err(e) => return Out::Differs(format!("read_{}", after(&format!("{e:?}"), ""))),
    };
    if let Some(u) = imp.unbuilt.first() {
        let s = format!("{:?}", u.why);
        let name = after(&s, "");
        return if name == "Pending" {
            Out::Unsupported(format!("read_pending_{}", after(&s, "waits: ")))
        } else {
            Out::Differs(format!("unbuilt_{name}_{}", after(&s, "cause: ")))
        };
    }
    if imp.built.len() != bodies.len() {
        return Out::Differs(format!("bodies_{}_not_{}", imp.built.len(), bodies.len()));
    }
    let mut total = 0.0;
    for (built, (_, src)) in imp.built.iter().zip(bodies) {
        // A horn torus's pole is a pinch, where two lobes meet: the one finding the made
        // body has too (`scx-check` tests/horn.rs), so it is not a difference.
        let pinch = src.faces().any(|f| match f.surface() {
            Surface::Torus(t) => t.pole().is_some(),
            _ => false,
        });
        // An edge of four uses is written as one edge for each wedge of material, which the
        // reader joins again (PF1070): no finding is allowed for it.
        let pinch_only = |f: &scx_check::Finding| {
            pinch && matches!(f, scx_check::Finding::VertexNotManifold { pieces: 2, .. })
        };
        // What the check leaves undecided on the body itself (the radial order of faces
        // tangent along an edge of four uses) it may leave undecided on the body read back.
        let kinds = |f: &scx_check::Findings| -> Vec<_> {
            f.undecided.iter().map(core::mem::discriminant).collect()
        };
        let own = with_cx(|cx| scx_check::check(src, cx, scx_check::Scope::Import));
        let undecided_as_own = built.findings.undecided.is_empty()
            || own.is_ok_and(|own| kinds(&own) == kinds(&built.findings));
        if !built.findings.list.iter().all(pinch_only) || !undecided_as_own {
            return Out::Differs("findings".to_owned());
        }
        if built.kind != SolidOrSheet::Solid {
            return Out::Differs("not_a_solid".to_owned());
        }
        let (was, now) = (counts(src), counts(&built.body));
        if was != now {
            return Out::Differs(format!("counts_{was:?}_to_{now:?}"));
        }
        match volume(&built.body) {
            Ok(v) if v > 0.0 => total += v,
            Ok(v) => return Out::Differs(format!("sign_{}", if v < 0.0 { "neg" } else { "zero" })),
            Err(e) => return Out::Differs(format!("volume_{e}").replace(' ', "_")),
        }
    }
    if let Some(v) = want.vol {
        let rel = (total - v).abs() / v.abs().max(1.0);
        if rel > REL {
            return Out::Differs(format!("volume_{rel:.0e}"));
        }
    }
    let (f, s): (usize, usize) = imp
        .built
        .iter()
        .map(|b| counts(&b.body))
        .fold((0, 0), |a, c| (a.0 + c.0, a.1 + c.1));
    if want.faces.is_some_and(|n| n != f) {
        return Out::Differs(format!("faces_{f}_not_{}", want.faces.unwrap_or(0)));
    }
    if want.shells.is_some_and(|n| n != s) {
        return Out::Differs(format!("shells_{s}_not_{}", want.shells.unwrap_or(0)));
    }
    let detail = format!("faces{f}_shells{s}");
    if want.vol.is_some() {
        Out::MatchTruth(detail)
    } else {
        Out::MatchPin(detail)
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

fn made<X>(r: Result<scx_make::Made<X>, scx_make::MakeError>, what: &str) -> R<Brep> {
    r.map(|m| m.body).map_err(|e| unsup(what, e))
}

fn bx(lo: [f64; 3], d: [f64; 3]) -> R<Brep> {
    made(
        scx_make::block(
            &world(lo),
            d.map(mm),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "block",
    )
}

fn cyl(fr: &Frame, r: f64, h: f64) -> R<Brep> {
    made(
        scx_make::cylinder(
            fr,
            mm(r),
            mm(h),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "cylinder",
    )
}

fn ball(c: [f64; 3], r: f64) -> R<Brep> {
    made(
        scx_make::sphere(
            &world(c),
            mm(r),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "sphere",
    )
}

fn cone(r0: f64, r1: f64, h: f64) -> R<Brep> {
    made(
        scx_make::cone(
            &world([0.0; 3]),
            [mm(r0), mm(r1)],
            mm(h),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "cone",
    )
}

fn torus(major: f64, minor: f64) -> R<Brep> {
    made(
        scx_make::torus(
            &world([0.0; 3]),
            mm(major),
            mm(minor),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "torus",
    )
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> R<Brep> {
    with_cx(|cx| boolean(a, b, o, cx))
        .map(|d| d.body)
        .map_err(|e| unsup("boolean", e))
}

fn p2(p: (f64, f64)) -> Point2 {
    Point2::new(p.0, p.1)
}

fn ln(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p2(a), p2(b))
}

fn arc(c: (f64, f64), a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::arc(p2(c), p2(a), p2(b), Sense::Forward)
}

/// The quadratic Bezier through `a`, `b`, `c` as the cubic Bezier it is (degree elevated).
fn quadratic(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> Segment {
    let at = |p: (f64, f64), q: (f64, f64)| {
        (p.0 + 2.0 / 3.0 * (q.0 - p.0), p.1 + 2.0 / 3.0 * (q.1 - p.1))
    };
    Segment::cubic(p2(a), p2(at(a, b)), p2(at(c, b)), p2(c))
}

/// A square of circumradius `r` turned by `turn` degrees, from corner `45 + turn` degrees.
fn square(r: f64, turn: f64) -> Vec<Segment> {
    let corner = |i: usize| {
        let a = (45.0 + 90.0 * i as f64 + turn).to_radians();
        (r * a.cos(), r * a.sin())
    };
    (0..4).map(|i| ln(corner(i), corner((i + 1) % 4))).collect()
}

fn lofted_squares() -> R<Brep> {
    let sections = [
        scx_make::loft::Section::new(world([3.0, 4.0, 5.0]), square(2.0, 0.0)),
        scx_make::loft::Section::new(world([3.0, 4.0, 11.0]), square(1.0, 30.0)),
    ];
    scx_make::loft::loft(
        &sections,
        &scx_make::loft::Loft::new(scx_make::loft::LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map(|m| m.body)
    .map_err(|e| unsup("loft", e))
}

/// `body` written, then read once for each of its `n` FACE_OUTER_BOUND records with that record's
/// orientation flag reversed: each reading is one built solid of volume `volume`, no findings.
fn reversed_bounds(body: &Brep, want_volume: f64, n: usize) -> Out {
    let written = with_cx(|cx| {
        write_bodies(
            "part",
            &[Body::new("body", body)],
            &WriteOptions::default(),
            cx,
        )
    });
    let text = match written {
        Ok(w) => w.into_parts().0.text,
        Err(e) => {
            return Out::Unsupported(format!("write_{}", after(&format!("{e:?}"), "cause: ")));
        }
    };
    let lines: Vec<&str> = text.lines().collect();
    let bounds: Vec<usize> = (0..lines.len())
        .filter(|&i| lines[i].contains("FACE_OUTER_BOUND("))
        .collect();
    if bounds.len() != n {
        return Out::Differs(format!("bounds_{}_not_{n}", bounds.len()));
    }
    for (k, &i) in bounds.iter().enumerate() {
        let flipped = if lines[i].contains(".T.") {
            lines[i].replacen(".T.", ".F.", 1)
        } else {
            lines[i].replacen(".F.", ".T.", 1)
        };
        let edited: Vec<&str> = lines
            .iter()
            .enumerate()
            .map(|(j, l)| if j == i { flipped.as_str() } else { l })
            .collect();
        let ex = match scx_p21::parse(&edited.join("\n")) {
            Ok(p) => p.exchange,
            Err(_) => return Out::Differs(format!("bound{k}_reparse")),
        };
        let imp = match with_cx(|cx| import(&ex, &ReadOptions::default(), cx)) {
            Ok(i) => i,
            Err(e) => {
                return Out::Differs(format!("bound{k}_read_{}", after(&format!("{e:?}"), "")));
            }
        };
        if imp.built.len() != 1 || !imp.unbuilt.is_empty() {
            return Out::Differs(format!("bound{k}_bodies_{}", imp.built.len()));
        }
        let b = &imp.built[0];
        if !b.findings.list.is_empty() || !b.findings.undecided.is_empty() {
            return Out::Differs(format!("bound{k}_findings"));
        }
        if b.kind != SolidOrSheet::Solid {
            return Out::Differs(format!("bound{k}_not_a_solid"));
        }
        match volume(&b.body) {
            Ok(v) if (v - want_volume).abs() <= 1e-9 * want_volume => {}
            Ok(v) => return Out::Differs(format!("bound{k}_volume_{v:.6}")),
            Err(e) => return Out::Differs(format!("bound{k}_volume_{e}").replace(' ', "_")),
        }
    }
    Out::MatchTruth(format!("bounds{n}"))
}

/// Adds `line` to the DATA section, before its `ENDSEC;`.
fn add_data(lines: &mut Vec<String>, line: String) {
    if let Some(at) = lines.iter().rposition(|l| l.trim() == "ENDSEC;") {
        lines.insert(at, line);
    }
}

/// The first EDGE_CURVE line of `text`: (line index, edge id, start vertex id, rest after the start).
fn first_edge(lines: &[String]) -> Option<(usize, String, String, String)> {
    for (i, l) in lines.iter().enumerate() {
        if let Some(at) = l.find("=EDGE_CURVE('',#") {
            let id = l[..at].to_owned();
            let rest = &l[at + "=EDGE_CURVE('',".len()..];
            let end = rest.find(',')?;
            return Some((i, id, rest[..end].to_owned(), rest[end..].to_owned()));
        }
    }
    None
}

/// The CARTESIAN_POINT id a VERTEX_POINT line `vertex` (`#n`) stands on.
fn vertex_point(lines: &[String], vertex: &str) -> Option<String> {
    let key = format!("{vertex}=VERTEX_POINT('',");
    let l = lines.iter().find(|l| l.starts_with(&key))?;
    Some(l[key.len()..l.rfind(')')?].to_owned())
}

/// What an edited exchange must give.
enum Edited {
    /// One built solid of this volume with this many faces.
    Solid(f64, usize),
    /// No body built: the solid is refused.
    Refused,
}

/// A box written, then its exchange text edited by `edit` and read with the option that joins what
/// the file writes twice (`closing_gaps`: scx's importer makes no change to the file's topology
/// by default, 74 R3, where the pin joins a vertex written twice and an edge written twice
/// always) (given the lines, which it may
/// extend), parsed and read, and judged against `want`.
fn edited_box(edit: impl Fn(&mut Vec<String>) -> Option<()>, want: &Edited) -> Out {
    let body = match bx([0.0; 3], [2.0, 3.0, 4.0]) {
        Ok(b) => b,
        Err(o) => return o,
    };
    let written = with_cx(|cx| {
        write_bodies(
            "part",
            &[Body::new("body", &body)],
            &WriteOptions::default(),
            cx,
        )
    });
    let Ok(w) = written else {
        return Out::Unsupported("write_box".to_owned());
    };
    let mut lines: Vec<String> = w.into_parts().0.text.lines().map(str::to_owned).collect();
    if edit(&mut lines).is_none() {
        return Out::Differs("edit_not_applied".to_owned());
    }
    let ex = match scx_p21::parse(&lines.join("\n")) {
        Ok(p) => p.exchange,
        Err(_) => return Out::Differs("reparse".to_owned()),
    };
    let imp = match with_cx(|cx| import(&ex, &ReadOptions::default().closing_gaps(), cx)) {
        Ok(i) => i,
        Err(e) => return Out::Differs(format!("read_{}", after(&format!("{e:?}"), ""))),
    };
    match want {
        Edited::Refused => {
            if !imp.built.is_empty() {
                return Out::Differs("built_not_refused".to_owned());
            }
            match imp.unbuilt.first() {
                Some(u) => Out::MatchPin(format!("refused_{}", after(&format!("{:?}", u.why), ""))),
                None => Out::Differs("nothing_read".to_owned()),
            }
        }
        Edited::Solid(v, faces) => {
            if !imp.unbuilt.is_empty() || imp.built.len() != 1 {
                let why = imp
                    .unbuilt
                    .first()
                    .map_or_else(String::new, |u| after(&format!("{:?}", u.why), ""));
                return Out::Differs(format!(
                    "bodies_{}_unbuilt_{}_{why}",
                    imp.built.len(),
                    imp.unbuilt.len()
                ));
            }
            let b = &imp.built[0];
            if !b.findings.list.is_empty() || b.kind != SolidOrSheet::Solid {
                return Out::Differs("findings_or_kind".to_owned());
            }
            let n = counts(&b.body).0;
            if n != *faces {
                return Out::Differs(format!("faces_{n}_not_{faces}"));
            }
            match volume(&b.body) {
                Ok(x) if (x - v).abs() <= 1e-9 * v => Out::MatchTruth(format!("faces{n}")),
                Ok(x) => Out::Differs(format!("volume_{x:.6}")),
                Err(e) => Out::Differs(format!("volume_{e}").replace(' ', "_")),
            }
        }
    }
}

/// The first edge of the box starting at a second vertex `dx` mm (along x) from its corner.
fn second_start_vertex(dx: f64) -> impl Fn(&mut Vec<String>) -> Option<()> {
    move |lines| {
        let (i, id, start, rest) = first_edge(lines)?;
        let cp = vertex_point(lines, &start)?;
        let at = if dx == 0.0 {
            cp
        } else {
            let l = lines
                .iter()
                .find(|l| l.starts_with(&format!("{cp}=CARTESIAN_POINT")))?;
            let _ = l;
            add_data(lines, format!("#9000=CARTESIAN_POINT('',({dx:?},0.,0.));"));
            "#9000".to_owned()
        };
        add_data(lines, format!("#9001=VERTEX_POINT('',{at});"));
        lines[i] = format!("{id}=EDGE_CURVE('',#9001{rest}");
        Some(())
    }
}

/// The first edge's EDGE_CURVE written twice on one curve record, its first use on the copy.
fn edge_written_twice(lines: &mut Vec<String>) -> Option<()> {
    let (i, id, _, _) = first_edge(lines)?;
    let copy = lines[i].replacen(&id, "#9002", 1);
    let key = format!(",*,*,{id},");
    let j = lines
        .iter()
        .position(|l| l.contains("ORIENTED_EDGE(") && l.contains(&key))?;
    lines[j] = lines[j].replacen(&key, ",*,*,#9002,", 1);
    add_data(lines, copy);
    Some(())
}

fn region(segs: Vec<Segment>) -> R<Region> {
    Region::new(segs, vec![], Document::default().resolution()).map_err(|e| unsup("region", e))
}

/// The polygon through `pts` (not repeated), counterclockwise.
fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    let n = pts.len();
    (0..n).map(|i| ln(pts[i], pts[(i + 1) % n])).collect()
}

fn extruded(segs: Vec<Segment>, h: f64) -> R<Brep> {
    made(
        scx_make::extrude(
            &region(segs)?,
            &world([0.0; 3]),
            scx_make::Span::new(mm(0.0), mm(h)),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "extrude",
    )
}

/// A part turned about the world's z from its `(rho, z)` profile.
fn turned(segs: Vec<Segment>, turn: Turn) -> R<Brep> {
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    made(
        scx_make::revolve(
            &region(segs)?,
            &up,
            turn,
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "revolve",
    )
}

/// The slot (stadium) of half-width `r` and straight length `l`, as lines and two half circles.
fn slot(l: f64, r: f64) -> Vec<Segment> {
    vec![
        ln((0.0, -r), (l, -r)),
        arc((l, 0.0), (l, -r), (l, r)),
        ln((l, r), (0.0, r)),
        arc((0.0, 0.0), (0.0, r), (0.0, -r)),
    ]
}

/// A rectangle `w` by `d` with corners rounded at `r`.
fn rounded_rect(w: f64, d: f64, r: f64) -> Vec<Segment> {
    vec![
        ln((r, 0.0), (w - r, 0.0)),
        arc((w - r, r), (w - r, 0.0), (w, r)),
        ln((w, r), (w, d - r)),
        arc((w - r, d - r), (w, d - r), (w - r, d)),
        ln((w - r, d), (r, d)),
        arc((r, d - r), (r, d), (0.0, d - r)),
        ln((0.0, d - r), (0.0, r)),
        arc((r, r), (0.0, r), (r, 0.0)),
    ]
}

/// The hemisphere of radius `r` turned from its quarter disc.
fn hemisphere(r: f64) -> R<Brep> {
    turned(
        vec![
            ln((0.0, 0.0), (r, 0.0)),
            arc((0.0, 0.0), (r, 0.0), (0.0, r)),
            ln((0.0, r), (0.0, 0.0)),
        ],
        Turn::Full,
    )
}

fn rounded_cube(a: f64, r: f64) -> R<Brep> {
    let b = bx([0.0; 3], [a, a, a])?;
    let edges: Vec<_> = b
        .edges()
        .filter_map(|e| matches!(e.shape(), EdgeShape::Curve { .. }).then_some(e.id()))
        .collect();
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    scx_blend::blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
        .map(|d| d.done.body)
        .map_err(|e| unsup("blend", e.name()))
}

// ---------------------------------------------------------------------------------------
// Cases

struct Case {
    id: String,
    run: Box<dyn Fn() -> Out + Send + Sync>,
}

fn id(file: &str, test: &str, step: &str) -> String {
    if step.is_empty() {
        format!("{file}::{test}")
    } else {
        format!("{file}::{test}#{step}")
    }
}

/// A case: build the bodies, write, read, judge.
fn rt(
    cs: &mut Vec<Case>,
    id: String,
    want: Want,
    build: impl Fn() -> R<Vec<Brep>> + Send + Sync + 'static,
) {
    cs.push(Case {
        id,
        run: Box::new(move || match build() {
            Ok(bs) => {
                let named: Vec<(&str, &Brep)> = bs.iter().map(|b| ("body", b)).collect();
                round_trip(&named, &want)
            }
            Err(o) => o,
        }),
    });
}

fn one(
    cs: &mut Vec<Case>,
    id: String,
    want: Want,
    build: impl Fn() -> R<Brep> + Send + Sync + 'static,
) {
    rt(cs, id, want, move || build().map(|b| vec![b]));
}

fn skips(cs: &mut Vec<Case>, file: &str, tests: &[&str], why: &'static str) {
    for t in tests {
        cs.push(Case {
            id: id(file, t, ""),
            run: Box::new(move || Out::Unsupported(format!("not-replayed-{why}"))),
        });
    }
}

fn write_cases(cs: &mut Vec<Case>) {
    one(
        cs,
        id(W, "a_box_is_written_right_side_out", ""),
        vol(30.0).faces(6).shells(1),
        || bx([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]),
    );
    one(
        cs,
        id(W, "a_union_and_a_cut_are_written_right_side_out", "union"),
        vol(15.0),
        || {
            op(
                &bx([0.0; 3], [2.0; 3])?,
                &bx([1.0; 3], [2.0; 3])?,
                BooleanOp::Union,
            )
        },
    );
    one(
        cs,
        id(W, "a_union_and_a_cut_are_written_right_side_out", "cut"),
        vol(7.0),
        || {
            op(
                &bx([0.0; 3], [2.0; 3])?,
                &bx([1.0; 3], [2.0; 3])?,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        cs,
        id(W, "a_cylinder_is_written_right_side_out", ""),
        vol(20.0 * PI).faces(3).shells(1),
        || cyl(&world([0.0; 3]), 2.0, 5.0),
    );
    // area of a 10 x 6 rectangle with corners rounded at 1.5, times a height of 4
    one(
        cs,
        id(
            W,
            "a_rounded_box_is_written_with_cylinders_and_reads_back",
            "",
        ),
        vol((60.0 - (4.0 - PI) * 2.25) * 4.0).faces(10).shells(1),
        || extruded(rounded_rect(10.0, 6.0, 1.5), 4.0),
    );
    one(
        cs,
        id(
            W,
            "a_sphere_a_cone_and_a_torus_are_written_right_side_out",
            "sphere",
        ),
        vol(36.0 * PI).faces(1),
        || ball([0.0; 3], 3.0),
    );
    one(
        cs,
        id(
            W,
            "a_sphere_a_cone_and_a_torus_are_written_right_side_out",
            "cone",
        ),
        vol(12.0 * PI).faces(2),
        || cone(3.0, 0.0, 4.0),
    );
    one(
        cs,
        id(
            W,
            "a_sphere_a_cone_and_a_torus_are_written_right_side_out",
            "frustum",
        ),
        vol(PI * 4.0 / 3.0 * 13.0).faces(3),
        || cone(3.0, 1.0, 4.0),
    );
    one(
        cs,
        id(
            W,
            "a_sphere_a_cone_and_a_torus_are_written_right_side_out",
            "torus",
        ),
        vol(2.0 * PI * PI * 5.0).faces(1),
        || torus(5.0, 1.0),
    );
    one(
        cs,
        id(W, "a_cavity_sealed_by_a_union_is_written_as_a_void", ""),
        vol(992.0).shells(2),
        || {
            op(
                &bx([0.0; 3], [10.0; 3])?,
                &bx([4.0; 3], [2.0; 3])?,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        cs,
        id(W, "a_cavity_is_written_as_a_void", ""),
        vol(1000.0 - 32.0 * PI / 3.0).shells(2),
        || {
            op(
                &bx([0.0; 3], [10.0; 3])?,
                &ball([5.0; 3], 2.0)?,
                BooleanOp::Subtract,
            )
        },
    );
    // two through holes of radius 3 along x and y in a 20 cube: the bicylinder's overlap is 16 r^3 / 3
    one(
        cs,
        id(
            W,
            "equal_diameter_perpendicular_intersecting_holes_are_written_valid_and_right_side_out",
            "",
        ),
        vol(8000.0 - (2.0 * PI * 9.0 * 20.0 - 16.0 * 27.0 / 3.0)),
        || {
            let block = bx([0.0; 3], [20.0; 3])?;
            let hx = cyl(
                &frame([0.0, 10.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                3.0,
                20.0,
            )?;
            let hy = cyl(
                &frame([10.0, 0.0, 10.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                3.0,
                20.0,
            )?;
            op(
                &op(&block, &hx, BooleanOp::Subtract)?,
                &hy,
                BooleanOp::Subtract,
            )
        },
    );
    // A 2 x 3 x 5 box has volume 30; the same box with a centred unit cavity, 29. Each
    // FACE_OUTER_BOUND of the written exchange is reversed in turn (6 bounds, 12 with the
    // cavity), and every reading must still be the one solid at its volume.
    cs.push(Case {
        id: id(
            W,
            "a_reversed_bound_in_a_closed_shell_keeps_the_box_volume",
            "",
        ),
        run: Box::new(|| match bx([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]) {
            Ok(b) => reversed_bounds(&b, 30.0, 6),
            Err(o) => o,
        }),
    });
    cs.push(Case {
        id: id(
            W,
            "a_reversed_bound_keeps_the_cavity_inside_the_material",
            "",
        ),
        run: Box::new(|| {
            let hollow = bx([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]).and_then(|o| {
                op(
                    &o,
                    &bx([1.5, -1.0, 6.0], [1.0, 1.0, 1.0])?,
                    BooleanOp::Subtract,
                )
            });
            match hollow {
                Ok(b) => reversed_bounds(&b, 29.0, 12),
                Err(o) => o,
            }
        }),
    });
    skips(
        cs,
        W,
        &["an_inside_out_torus_is_written_right_side_out_and_reads_back"],
        "inside_out_body_input_no_scx_make_entry",
    );
    skips(
        cs,
        W,
        &["same_sense_follows_swapped_and_inside_out_parameterisations"],
        "swapped_parameterisation_input_no_scx_make_entry",
    );
    // A loft (degree 1) of a square of circumradius 2 to one of circumradius 1 turned by 30
    // degrees, 6 above it: V = h/6 (A0 + 4 Am + A1) = 20 + 4 sqrt(3), the mid section a square
    // of circumradius |P + Q| / 2 with |P + Q|^2 = 5 + 2 sqrt(3).
    one(
        cs,
        id(W, "a_lofted_b_spline_solid_is_written_right_side_out", ""),
        vol(20.0 + 4.0 * 3.0_f64.sqrt()),
        lofted_squares,
    );
    // A swept quadratic Bezier profile: its side is a surface of linear extrusion. The region
    // under the parabola (0, 0), (5, 10), (10, 0) is 100 / 3; 6 tall, 200.
    one(
        cs,
        id(W, "an_extruded_spline_is_written_right_side_out", ""),
        vol(200.0),
        || {
            extruded(
                vec![
                    quadratic((0.0, 0.0), (5.0, 10.0), (10.0, 0.0)),
                    ln((10.0, 0.0), (0.0, 0.0)),
                ],
                6.0,
            )
        },
    );
    // A revolved profile with a Bezier side, (rho, z): (2, 0) (4, 2) (2, 4), back by (1, 4) and
    // (1, 0); by Pappus its volume is 2 pi 12.4.
    one(
        cs,
        id(W, "a_revolved_spline_is_written_right_side_out", ""),
        vol(24.8 * PI),
        || {
            turned(
                vec![
                    quadratic((2.0, 0.0), (4.0, 2.0), (2.0, 4.0)),
                    ln((2.0, 4.0), (1.0, 4.0)),
                    ln((1.0, 4.0), (1.0, 0.0)),
                    ln((1.0, 0.0), (2.0, 0.0)),
                ],
                Turn::Full,
            )
        },
    );
}

fn export_cases(cs: &mut Vec<Case>) {
    let t = "every_primitive_exports_validates_and_keeps_its_volume";
    one(cs, id(E, t, "box"), vol(6000.0).faces(6), || {
        bx([0.0; 3], [10.0, 20.0, 30.0])
    });
    one(cs, id(E, t, "cylinder"), vol(PI * 4.0 * 7.0), || {
        cyl(&world([0.0; 3]), 2.0, 7.0)
    });
    one(cs, id(E, t, "sphere"), vol(4.0 / 3.0 * PI * 8.0), || {
        ball([0.0; 3], 2.0)
    });
    one(cs, id(E, t, "cone"), vol(PI * 9.0 * 5.0 / 3.0), || {
        cone(3.0, 0.0, 5.0)
    });
    one(
        cs,
        id(E, t, "frustum"),
        vol(PI * 5.0 / 3.0 * (9.0 + 6.0 + 4.0)),
        || cone(3.0, 2.0, 5.0),
    );
    one(
        cs,
        id(E, t, "torus"),
        vol(2.0 * PI * PI * 4.0 * 1.0),
        || torus(4.0, 1.0),
    );
    // volume 2 pi^2 R r^2, here R = r = 3
    one(
        cs,
        id(E, t, "horn_torus"),
        vol(2.0 * PI * PI * 27.0),
        || torus(3.0, 3.0),
    );
    // Minkowski sum of a cube of side s with a ball of radius r
    one(
        cs,
        id(E, "a_rounded_cubes_corners_go_round_on_their_spheres", ""),
        {
            let (s, r) = (6.0_f64, 2.0_f64);
            vol(s.powi(3) + 6.0 * s * s * r + 3.0 * PI * s * r * r + 4.0 / 3.0 * PI * r.powi(3))
        },
        || rounded_cube(10.0, 2.0),
    );
    one(
        cs,
        id(E, "a_cone_of_rounding_angle_is_exported_as_a_cylinder", ""),
        vol(PI * 4.0 * 6.0),
        || cone(2.0, 2.0, 6.0),
    );
    one(
        cs,
        id(
            E,
            "a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary",
            "",
        ),
        vol(8000.0 - 25.0 * PI * 20.0),
        || {
            let hole = cyl(&world([5.0, 10.0, 0.0]), 5.0, 20.0)?;
            op(&bx([0.0; 3], [20.0; 3])?, &hole, BooleanOp::Subtract)
        },
    );
    one(
        cs,
        id(
            E,
            "a_blind_hole_tangent_to_a_side_leaves_the_side_a_crack",
            "",
        ),
        vol(8000.0 - 25.0 * PI * 10.0),
        || {
            let hole = cyl(&world([5.0, 10.0, 10.0]), 5.0, 10.0)?;
            op(&bx([0.0; 3], [20.0; 3])?, &hole, BooleanOp::Subtract)
        },
    );
    // a block with a pocket and a block that fills the pocket's opening: two bodies, one shell each
    rt(
        cs,
        id(
            E,
            "solids_touching_round_a_pocket_have_one_shell_each_and_no_void",
            "",
        ),
        vol(1000.0 - 8.0 + 8.0).shells(2),
        || {
            let pocket = op(
                &bx([0.0; 3], [10.0; 3])?,
                &bx([3.0, 3.0, 5.0], [4.0, 4.0, 5.0])?,
                BooleanOp::Subtract,
            )?;
            Ok(vec![pocket, bx([3.0, 3.0, 5.0], [4.0, 4.0, 5.0])?])
        },
    );
    skips(
        cs,
        E,
        &["every_primitive_goes_round_through_schema_4_unchanged"],
        "schema_4_writer_option",
    );
    skips(
        cs,
        E,
        &["the_export_order_renumbers_a_history_into_the_record"],
        "history_record_order",
    );
    skips(
        cs,
        E,
        &[
            "edges_are_on_smlibs_curves",
            "spline_points_match_de_boor_on_copied_points",
        ],
        "smlib_curve_records",
    );
    skips(
        cs,
        E,
        &[
            "a_faces_outer_area_reads_only_its_own_loop_and_is_unchanged",
            "hostile_arrays_are_errors_never_panics",
        ],
        "smlib_record_input",
    );
    skips(
        cs,
        E,
        &[
            "a_nurbs_edge_interval_a_rounding_past_its_knots_is_moved_onto_them",
            "a_trim_ending_a_dead_span_past_the_edges_end_is_cut_to_the_edge",
            "a_trims_interior_knots_a_rounding_past_its_end_are_the_end",
            "a_reversed_trim_with_a_dead_span_is_cut_at_the_edges_start",
            "a_micro_edges_trim_on_a_tiny_interval_keeps_its_span",
            "a_trim_on_an_interval_below_smlibs_knot_resolution_is_refused",
            "a_reversed_trim_starting_on_its_curves_first_knot_near_zero_is_the_edges",
            "a_trim_on_its_edge_is_unchanged",
            "a_trim_ending_on_the_quarter_line_its_circle_edge_ends_a_rounding_past_is_the_edges",
            "a_unit_trim_is_carried_onto_its_edge_only_where_it_lies_along_the_edge",
            "a_trim_past_its_edge_within_tolerance_keeps_its_interior_knots",
        ],
        "smlib_trim_rounding_scx_edges_carry_exact_intervals",
    );
}

fn topology_cases(cs: &mut Vec<Case>) {
    // The pin's hand-written Part 21 cubes, as the box scx writes with its exchange text edited.
    cs.push(Case {
        id: id(
            T,
            "a_corner_written_as_two_vertices_at_one_point_is_one_vertex",
            "",
        ),
        run: Box::new(|| edited_box(second_start_vertex(0.0), &Edited::Solid(24.0, 6))),
    });
    cs.push(Case {
        id: id(T, "a_loop_whose_ends_are_apart_is_still_refused", ""),
        run: Box::new(|| edited_box(second_start_vertex(1.0), &Edited::Refused)),
    });
    cs.push(Case {
        id: id(
            T,
            "edges_written_twice_on_one_curve_record_are_one_edge",
            "",
        ),
        run: Box::new(|| edited_box(edge_written_twice, &Edited::Solid(24.0, 6))),
    });
    one(
        cs,
        id(
            T,
            "a_cube_is_two_regions_six_faces_twelve_edges_eight_vertices",
            "",
        ),
        vol(1000.0).faces(6).shells(1),
        || bx([0.0; 3], [10.0; 3]),
    );
    one(
        cs,
        id(T, "a_cylinder_has_a_seam_used_twice_by_its_side", ""),
        vol(PI * 9.0 * 4.0).faces(3),
        || cyl(&world([0.0; 3]), 3.0, 4.0),
    );
    one(
        cs,
        id(T, "a_ball_bounded_by_its_seam_alone", ""),
        vol(4.0 / 3.0 * PI * 27.0).faces(1),
        || ball([0.0; 3], 3.0),
    );
    one(
        cs,
        id(T, "a_ball_bounded_by_vertex_loops_at_its_poles", ""),
        vol(4.0 / 3.0 * PI * 8.0).faces(1),
        || ball([1.0, 2.0, 3.0], 2.0),
    );
    one(
        cs,
        id(T, "a_cone_reaches_its_apex_through_a_vertex_loop", ""),
        vol(PI * 16.0 * 6.0 / 3.0).faces(2),
        || cone(4.0, 0.0, 6.0),
    );
    one(
        cs,
        id(T, "a_cone_with_its_seam_to_the_apex_gets_no_other", ""),
        vol(PI * 9.0 * 4.0 / 3.0).faces(2),
        || cone(3.0, 0.0, 4.0),
    );
    one(
        cs,
        id(
            T,
            "whole_turn_cone_faces_close_on_their_seam_beside_a_quarter_line",
            "",
        ),
        vol(PI * 9.0 * 2.0 / 3.0).faces(2),
        || cone(3.0, 0.0, 2.0),
    );
    one(
        cs,
        id(
            T,
            "a_dome_whose_rim_runs_through_both_poles_of_its_sphere",
            "",
        ),
        vol(2.0 / 3.0 * PI * 27.0),
        || hemisphere(3.0),
    );
    one(
        cs,
        id(
            T,
            "a_half_sphere_cap_centred_on_its_spheres_seam_keeps_its_sense",
            "",
        ),
        vol(2.0 / 3.0 * PI * 8.0),
        || hemisphere(2.0),
    );
    one(
        cs,
        id(
            T,
            "a_horn_torus_face_to_its_pole_has_a_form_that_ends_on_the_pole",
            "",
        ),
        vol(2.0 * PI * PI * 2.0 * 4.0),
        || torus(2.0, 2.0),
    );
    one(
        cs,
        id(
            T,
            "a_spindle_torus_a_hair_from_a_horn_ends_its_form_where_its_tube_crosses_the_axis",
            "",
        ),
        Want::default(),
        || torus(2.0, 2.5),
    );
    // quarter of a square-section ring: (1/2)(R2^2 - R1^2) h theta
    one(
        cs,
        id(T, "a_quarter_elbow_gets_a_seam_round_the_axis", ""),
        vol(0.5 * (16.0 - 9.0) * 2.0 * PI / 2.0),
        || {
            turned(
                poly(&[(3.0, 0.0), (4.0, 0.0), (4.0, 2.0), (3.0, 2.0)]),
                Turn::Partial {
                    from: 0.0,
                    to: PI / 2.0,
                },
            )
        },
    );
    one(
        cs,
        id(T, "a_plate_with_a_through_hole", ""),
        vol(20.0 * 20.0 * 3.0 - PI * 4.0 * 3.0),
        || {
            let hole = cyl(&world([10.0, 10.0, -1.0]), 2.0, 5.0)?;
            op(
                &bx([0.0; 3], [20.0, 20.0, 3.0])?,
                &hole,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        cs,
        id(T, "a_solid_with_a_void", ""),
        vol(1000.0 - 64.0).shells(2),
        || {
            op(
                &bx([0.0; 3], [10.0; 3])?,
                &bx([3.0; 3], [4.0; 3])?,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        cs,
        id(T, "a_faceted_brep_of_poly_loops_is_a_closed_solid", ""),
        vol(1.0 / 6.0).faces(4).shells(1),
        || {
            let c = [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]
            .map(|p| Point3::new(p[0], p[1], p[2]));
            let rings: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[0, 3, 2], &[1, 2, 3]];
            made(
                scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default())),
                "polyhedron",
            )
        },
    );
    skips(
        cs,
        T,
        &[
            "the_two_ends_of_an_edge_read_later_are_never_joined",
            "a_loop_through_three_vertices_at_one_point_joins_all_three",
            "faces_and_edges_written_against_their_sense_are_read_by_their_loops_and_vertices",
            "a_round_thinner_than_the_tolerance_reads",
            "a_hole_that_touches_its_faces_outer_loop_at_two_vertices_is_left_and_named",
            "a_line_edge_between_two_vertices_at_one_point_is_refused_as_a_closed_edge",
            "hostile_topology_is_an_error_never_a_panic",
        ],
        "hand_written_part21_fragment_scx_step_writes_only_valid_bodies",
    );
    skips(
        cs,
        T,
        &[
            "a_half_torus_between_its_rims_gets_a_seam_round_the_tube",
            "a_tube_swept_round_a_corner_reads_closed_whatever_its_second_legs_direction",
            "a_band_round_a_spindle_torus_gets_its_seam_on_a_quarter_line",
            "a_spindle_torus_band_splits_its_circle_just_short_of_a_vertex_near_the_quarter_line",
        ],
        "partial_torus_and_swept_tube_input_no_scx_make_entry",
    );
    skips(
        cs,
        T,
        &[
            "a_surface_model_of_open_shells_is_a_sheet",
            "a_closed_shell_beside_open_shells_reads_each_open_shell_as_a_sheet",
            "a_solid_with_a_void_and_a_face_left_out_keeps_its_cavity",
        ],
        "mixed_solid_and_sheet_input",
    );
}

fn assembly_cases(cs: &mut Vec<Case>) {
    one(
        cs,
        id(
            A,
            "a_box_assembled_from_its_parts_is_a_closed_solid_record",
            "",
        ),
        vol(6000.0).faces(6).shells(1),
        || bx([0.0; 3], [10.0, 20.0, 30.0]),
    );
    one(
        cs,
        id(A, "a_sphere_bounded_by_its_poles_is_the_whole_ball", ""),
        vol(4.0 / 3.0 * PI).faces(1),
        || ball([0.0; 3], 1.0),
    );
    one(
        cs,
        id(
            A,
            "a_cone_of_nearly_a_right_angle_is_its_plane_and_a_steeper_one_a_cone",
            "",
        ),
        vol(PI / 3.0 * 0.5 * (100.0 + 10.0 + 1.0)),
        || cone(10.0, 1.0, 0.5),
    );
    one(
        cs,
        id(
            A,
            "a_profile_revolved_through_the_entry_covers_its_face",
            "",
        ),
        vol(30.0 * PI),
        || {
            turned(
                poly(&[
                    (0.0, 0.0),
                    (3.0, 0.0),
                    (3.0, 2.0),
                    (2.0, 2.0),
                    (2.0, 5.0),
                    (0.0, 5.0),
                ]),
                Turn::Full,
            )
        },
    );
    one(
        cs,
        id(
            A,
            "an_ellipse_swept_across_its_parameter_origin_bounds_only_its_face",
            "",
        ),
        vol(0.0),
        || {
            Err(Out::Unsupported(
                "not-replayed-ellipse_region_in_scx_planar_segment".to_owned(),
            ))
        },
    );
    skips(
        cs,
        A,
        &[
            "a_spline_edge_off_its_plane_between_the_even_samples_keeps_its_face",
            "a_closed_shell_of_an_open_solid_keeps_its_role",
            "a_partial_edge_contact_is_ordered_by_geometry_instead_of_face_order",
            "an_edge_written_against_its_vertices_is_turned_round_and_noted",
            "a_vertex_far_off_its_edge_refuses_the_edge",
            "malformed_splines_are_refused",
            "weighted_control_points_that_overflow_are_refused",
            "an_edge_across_a_periodic_splines_seam_keeps_its_points",
            "parabola_and_hyperbola_edges_lie_on_their_conics",
            "a_seam_is_moved_into_the_widest_gap_round_the_face",
            "a_disagreement_on_a_face_names_the_files_face",
            "nested_loops_of_nearly_one_size_are_told_apart_whatever_their_parameterisation",
        ],
        "record_assembly_entry_points_scx_step_has_no_public_assembly_of_records",
    );
}

/// A placed assembly: `parts` and the root, read back; the count of placements and the volume
/// of the one body built.
fn assembly(placements: usize, distinct: bool) -> Out {
    let a = match bx([0.0; 3], [2.0, 3.0, 4.0]) {
        Ok(b) => b,
        Err(o) => return o,
    };
    let b = match cyl(&world([0.0; 3]), 1.0, 2.0) {
        Ok(b) => b,
        Err(o) => return o,
    };
    let leaf_a = Part {
        name: "leaf_a",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("a", &a)],
        children: vec![],
        ..Part::default()
    };
    let leaf_b = Part {
        name: "leaf_b",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("b", &b)],
        children: vec![],
        ..Part::default()
    };
    let children = (0..placements)
        .map(|i| {
            Child::new(
                if distinct && i % 2 == 1 { 1 } else { 0 },
                world([10.0 * i as f64, 0.0, 0.0]),
            )
        })
        .collect();
    let root = Part {
        name: "root",
        part_number: "",
        revision: "",
        bodies: vec![],
        children,
        ..Part::default()
    };
    let parts = [leaf_a, leaf_b, root];
    let w = match with_cx(|cx| write(&parts, 2, &WriteOptions::default(), cx)) {
        Ok(w) => w,
        Err(e) => return Out::Unsupported(format!("write_{}", after(&format!("{e:?}"), ""))),
    };
    let Ok(ex) = scx_p21::parse(&w.into_parts().0.text).map(|p| p.exchange) else {
        return Out::Differs("reparse".to_owned());
    };
    let imp = match with_cx(|cx| import(&ex, &ReadOptions::default(), cx)) {
        Ok(i) => i,
        Err(e) => return Out::Differs(format!("read_{}", after(&format!("{e:?}"), ""))),
    };
    let want_bodies = if distinct && placements > 1 { 2 } else { 1 };
    if imp.built.len() != want_bodies || !imp.unbuilt.is_empty() {
        return Out::Differs(format!("bodies_{}_not_{want_bodies}", imp.built.len()));
    }
    let placed = imp.read.products.placed.len();
    if placed != placements {
        return Out::Differs(format!("placements_{placed}_not_{placements}"));
    }
    let want_v = if distinct && placements > 1 {
        let n_b = placements / 2;
        (placements - n_b) as f64 * 24.0 + n_b as f64 * 2.0 * PI
    } else {
        placements as f64 * 24.0
    };
    let got: f64 = imp
        .read
        .products
        .placed
        .iter()
        .filter_map(|p| imp.built.iter().find(|b| b.entity == p.body))
        .map(|b| volume(&b.body).unwrap_or(f64::NAN))
        .sum();
    if (got - want_v).abs() > REL * want_v {
        return Out::Differs(format!("volume_{:.0e}", (got - want_v).abs() / want_v));
    }
    Out::MatchTruth(format!("bodies{}_placed{placed}", imp.built.len()))
}

// ---------------------------------------------------------------------------------------
// Spline bodies (88 `PT700`): the faces and edges the test's file lists, laid out with
// `scx_make::spline_body`. Where the file leaves a seam for the reader to add (a wall bounded by
// its rims alone), the seam is given here, a ruling at the surface's u = 0, and the rim it ends
// on is split there.

fn spline(body: &SplineBody) -> R<Brep> {
    made(with_cx(|cx| scx_make::spline_body(body, cx)), "spline_body")
}

fn knots(d: usize, k: &[f64]) -> R<scx_nurbs::KnotVector> {
    scx_nurbs::KnotVector::new(d, k.to_vec()).map_err(|e| unsup("knots", e))
}

/// The knots of `values` repeated by `mults`.
fn expand(values: &[f64], mults: &[usize]) -> Vec<f64> {
    values
        .iter()
        .zip(mults)
        .flat_map(|(k, m)| std::iter::repeat_n(*k, *m))
        .collect()
}

fn nurbs_curve(d: usize, k: &[f64], p: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> R<Curve> {
    scx_nurbs::NurbsCurve::new(knots(d, k)?, p, w)
        .map(|c| Curve::Nurbs(Arc::new(c)))
        .map_err(|e| unsup("nurbs_curve", e))
}

fn plane(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Surface {
    Surface::Plane(scx_surface::Plane::new(frame(o, n, x)))
}

fn segment(a: [f64; 3], b: [f64; 3]) -> R<Curve> {
    nurbs_curve(1, &[0.0, 0.0, 1.0, 1.0], vec![a, b], None)
}

fn whole(a: f64, b: f64) -> R<Extent1d> {
    Extent1d::new(a, b).ok_or_else(|| Out::Unsupported("input_interval".to_owned()))
}

fn sp(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn edge(curve: Curve, interval: Extent1d, ends: [usize; 2]) -> SplineEdge {
    SplineEdge {
        curve,
        interval,
        ends,
        accuracy: None,
    }
}

fn face(surface: Surface, front: Sense, loops: Vec<Vec<(usize, Sense)>>) -> SplineFace {
    SplineFace {
        pcurves: Vec::new(),
        surface,
        front,
        loops,
    }
}

const FW: Sense = Sense::Forward;
const RV: Sense = Sense::Reversed;

/// `cylinder_spline_rims.step`: a cylinder of radius 10 and height 5 whose rims are closed
/// rational cubic splines of two half circles, the top one starting at angle 2. The seam is the
/// ruling at angle 0, and the top rim is split where it crosses it.
fn cylinder_with_spline_rims() -> R<Brep> {
    let (r, h) = (10.0, 5.0);
    let k = expand(&[0.0, 1.0, 2.0], &[4, 3, 4]);
    let third = 1.0 / 3.0;
    let w = vec![1.0, third, third, 1.0, third, third, 1.0];
    let bottom = nurbs_curve(
        3,
        &k,
        vec![
            [10.0, 0.0, 0.0],
            [10.0, 20.0, 0.0],
            [-10.0, 20.0, 0.0],
            [-10.0, 0.0, 0.0],
            [-10.0, -20.0, 0.0],
            [10.0, -20.0, 0.0],
            [10.0, 0.0, 0.0],
        ],
        Some(w.clone()),
    )?;
    let (a, b) = (4.161_468_365_471_424, 9.092_974_268_256_818);
    let (c, d) = (22.347_416_901_985_06, 0.770_037_537_313_969);
    let (e, f) = (14.024_480_171_042_21, 17.415_910_999_199_667);
    let top = nurbs_curve(
        3,
        &k,
        vec![
            [-a, b, h],
            [-c, d, h],
            [-e, -f, h],
            [a, -b, h],
            [c, -d, h],
            [e, f, h],
            [-a, b, h],
        ],
        Some(w),
    )?;
    // The top rim's second half runs from angle 2 + pi to 2 + 2 pi, past angle 0 (y = 0, x > 0)
    // once: y rises through 0 there.
    let (mut lo, mut hi) = (1.0, 2.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if top.point(mid).y < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let cut = 0.5 * (lo + hi);
    let at = top.point(cut);
    let wall = Surface::Cylinder(
        scx_surface::Cylinder::new(world([0.0; 3]), mm(r), FW).map_err(|e| unsup("cylinder", e))?,
    );
    let body = SplineBody {
        collapsed: Vec::new(),
        points: vec![sp([r, 0.0, 0.0]), at, sp([-a, b, h])],
        edges: vec![
            edge(bottom, whole(0.0, 2.0)?, [0, 0]),
            edge(top.clone(), whole(cut, 2.0)?, [1, 2]),
            edge(top, whole(0.0, cut)?, [2, 1]),
            edge(
                segment([r, 0.0, 0.0], [at.x, at.y, at.z])?,
                whole(0.0, 1.0)?,
                [0, 1],
            ),
        ],
        faces: vec![
            face(
                wall,
                FW,
                vec![vec![(0, FW), (3, FW), (2, RV), (1, RV), (3, RV)]],
            ),
            face(
                plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                RV,
                vec![vec![(0, FW)]],
            ),
            face(
                plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                FW,
                vec![vec![(1, FW), (2, FW)]],
            ),
        ],
        kind: BodyKind::Solid,
    };
    spline(&body)
}

fn spline_body_cases(cs: &mut Vec<Case>) {
    let t = "a_cylinder_whose_rims_are_splines_of_two_half_circles_keeps_its_wall";
    one(
        cs,
        id(S, t, ""),
        vol(500.0 * PI).faces(3),
        cylinder_with_spline_rims,
    );
    // The wall is a closed B-spline whose cut the seam (start 0) or the rims (start 0.3)
    // cross: its period carries the pcurves across (88 `PT700c`).
    let t = "a_closed_spline_wall_with_a_curved_seam_keeps_all_faces";
    for (label, start) in [("start0", 0.0), ("start0_3", 0.3)] {
        one(cs, id(S, t, label), vol(100.0 * PI).faces(3), move || {
            spline_band_with_seam(start, 0.02)
        });
    }
}

/// `spline_band_step_with_seam`: a tube of radius 5 and height 4 whose wall is one rational
/// quadratic spline closed round it (four quarter arcs from angle `start`, double knots), its
/// rims the same circle from angle 0 as closed edges, and its seam a cubic from `(5, 0, 0)` to
/// `(5, 0, 4)` bowed `bend` either way across angle 0 (so across the wall's cut at start 0).
fn spline_band_with_seam(start: f64, bend: f64) -> R<Brep> {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, SQRT_2, TAU};
    let (r, h) = (5.0, 4.0);
    let quarters = |a0: f64, z: f64| -> Vec<([f64; 3], f64)> {
        (0..9)
            .map(|k| {
                let a = a0 + f64::from(k) * FRAC_PI_4;
                let (d, w) = if k % 2 == 0 {
                    (r, 1.0)
                } else {
                    (r * SQRT_2, FRAC_1_SQRT_2)
                };
                ([d * a.cos(), d * a.sin(), z], w)
            })
            .collect()
    };
    let k = expand(
        &[0.0, FRAC_PI_2, 2.0 * FRAC_PI_2, 3.0 * FRAC_PI_2, TAU],
        &[3, 2, 2, 2, 3],
    );
    let rim = |z: f64| {
        let (p, w): (Vec<_>, Vec<_>) = quarters(0.0, z).into_iter().unzip();
        nurbs_curve(2, &k, p, Some(w))
    };
    let seam = nurbs_curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![
            [r, 0.0, 0.0],
            [r, bend, h / 3.0],
            [r, -bend, 2.0 * h / 3.0],
            [r, 0.0, h],
        ],
        None,
    )?;
    let (lo, hi) = (quarters(start, 0.0), quarters(start, h));
    let pts: Vec<[f64; 3]> = lo.iter().zip(&hi).flat_map(|(a, b)| [a.0, b.0]).collect();
    let ws: Vec<f64> = lo.iter().flat_map(|a| [a.1, a.1]).collect();
    let pts = scx_nurbs_surface::Net::new(9, 2, pts).map_err(|e| unsup("nurbs_surface", e))?;
    let ws = scx_nurbs_surface::Net::new(9, 2, ws).map_err(|e| unsup("nurbs_surface", e))?;
    let wall = scx_nurbs_surface::NurbsSurface::new(
        knots(2, &k)?,
        knots(1, &[0.0, 0.0, h, h])?,
        pts,
        Some(ws),
    )
    .map_err(|e| unsup("nurbs_surface", e))?;
    let whole_turn = whole(0.0, TAU)?;
    let body = SplineBody {
        collapsed: Vec::new(),
        points: vec![sp([r, 0.0, 0.0]), sp([r, 0.0, h])],
        edges: vec![
            edge(rim(0.0)?, whole_turn, [0, 0]),
            edge(rim(h)?, whole_turn, [1, 1]),
            edge(seam, whole(0.0, 1.0)?, [0, 1]),
        ],
        faces: vec![
            // Round the bottom counter-clockwise about +z, up the seam, back round the top and
            // down the seam: the wall's natural normal points out.
            face(
                Surface::Nurbs(Arc::new(wall)),
                FW,
                vec![vec![(0, FW), (2, FW), (1, RV), (2, RV)]],
            ),
            face(
                plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                RV,
                vec![vec![(0, FW)]],
            ),
            face(
                plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                FW,
                vec![vec![(1, FW)]],
            ),
        ],
        kind: BodyKind::Solid,
    };
    spline(&body)
}

fn step_in_cases(cs: &mut Vec<Case>) {
    one(
        cs,
        id(S, "seam_only_sphere_imports_as_a_whole_ball", ""),
        vol(4.0 / 3.0 * PI * 8.0).faces(1),
        || ball([0.0; 3], 2.0),
    );
    one(
        cs,
        id(S, "reversed_seam_only_sphere_imports_as_a_whole_ball", ""),
        vol(4.0 / 3.0 * PI).faces(1),
        || ball([1.0, 1.0, 1.0], 1.0),
    );
    one(
        cs,
        id(S, "seam_only_torus_imports_as_a_whole_ring", ""),
        vol(2.0 * PI * PI * 6.0 * 4.0).faces(1),
        || torus(6.0, 2.0),
    );
    one(
        cs,
        id(
            S,
            "a_ball_written_as_a_cap_and_the_rest_round_it_imports_whole",
            "",
        ),
        vol(4.0 / 3.0 * PI * 125.0).faces(1),
        || ball([0.0; 3], 5.0),
    );
    let t = "round_trip_primitives";
    one(cs, id(S, t, "box"), vol(24.0).faces(6), || {
        bx([0.0; 3], [2.0, 3.0, 4.0])
    });
    one(
        cs,
        id(S, t, "cylinder"),
        vol(PI * 3.0 * 3.0 * 5.0).faces(3),
        || cyl(&world([0.0; 3]), 3.0, 5.0),
    );
    one(
        cs,
        id(S, t, "cone"),
        vol(PI * 4.0 * 6.0 / 3.0).faces(2),
        || cone(2.0, 0.0, 6.0),
    );
    one(
        cs,
        id(S, t, "sphere"),
        vol(4.0 / 3.0 * PI * 8.0).faces(1),
        || ball([1.0, 2.0, 3.0], 2.0),
    );
    one(
        cs,
        id(S, t, "torus"),
        vol(2.0 * PI * PI * 3.0 * 1.0).faces(1),
        || torus(3.0, 1.0),
    );
    // three quarters of a ring of section 1 by 2 at radius 3 to 4
    one(
        cs,
        id(S, "shelled_three_quarter_tube_round_trips", ""),
        vol(0.5 * 7.0 * 2.0 * 1.5 * PI),
        || {
            turned(
                poly(&[(3.0, 0.0), (4.0, 0.0), (4.0, 2.0), (3.0, 2.0)]),
                Turn::Partial {
                    from: 0.0,
                    to: 1.5 * PI,
                },
            )
        },
    );
    one(
        cs,
        id(S, "mirrored_revolved_faces_round_trip", ""),
        vol(30.0 * PI),
        || {
            turned(
                poly(&[
                    (0.0, 0.0),
                    (3.0, 0.0),
                    (3.0, 2.0),
                    (2.0, 2.0),
                    (2.0, 5.0),
                    (0.0, 5.0),
                ]),
                Turn::Full,
            )
        },
    );
    // a slot of half-width 2 and straight length 6: area 4 * 6 + pi * 4
    one(
        cs,
        id(S, "rounded_slot_exports_cylinders", ""),
        vol((24.0 + 4.0 * PI) * 3.0).faces(6),
        || extruded(slot(6.0, 2.0), 3.0),
    );
    one(
        cs,
        id(S, "horn_torus_written_as_one_spline_face", ""),
        vol(2.0 * PI * PI * 2.0 * 4.0),
        || torus(2.0, 2.0),
    );
    one(
        cs,
        id(
            S,
            "a_dome_of_revolution_split_through_its_pole_keeps_both_halves",
            "",
        ),
        vol(2.0 / 3.0 * PI * 64.0),
        || hemisphere(4.0),
    );
    one(
        cs,
        id(
            S,
            "a_face_winding_two_turns_round_its_cylinder_imports_whole",
            "",
        ),
        vol(PI * 4.0 * 9.0).faces(3),
        || cyl(&world([0.0; 3]), 2.0, 9.0),
    );
    one(
        cs,
        id(
            S,
            "a_pocketed_cylinder_imports_the_same_whatever_order_its_bounds_are_listed_in",
            "",
        ),
        vol(PI * 25.0 * 8.0 - 2.0 * 2.0 * 3.0),
        || {
            let pocket = bx([-1.0, -1.0, 5.0], [2.0, 2.0, 4.0])?;
            op(
                &cyl(&world([0.0; 3]), 5.0, 8.0)?,
                &pocket,
                BooleanOp::Subtract,
            )
            .and_then(|b| {
                if b.faces().len() > 3 {
                    Ok(b)
                } else {
                    Err(Out::Unsupported("input_pocket_not_cut".to_owned()))
                }
            })
        },
    );
    cs.push(Case {
        id: id(
            S,
            "one_solid_mapped_several_times_in_a_part_comes_in_at_each_placement",
            "",
        ),
        run: Box::new(|| assembly(3, false)),
    });
    cs.push(Case {
        id: id(S, "hand_written_assembly", ""),
        run: Box::new(|| assembly(2, true)),
    });
    cs.push(Case {
        id: id(S, "repeated_items_are_shared_and_one_use_items_are_not", ""),
        run: Box::new(|| assembly(4, false)),
    });
    cs.push(Case {
        id: id(
            S,
            "repeated_mapped_placements_count_toward_the_discovery_limit",
            "",
        ),
        run: Box::new(|| assembly(5, true)),
    });
    skips(
        cs,
        S,
        &[
            "recent_step_lookups_survive_more_than_four_live_imports",
            "large_imports_are_freed_with_their_last_user",
            "the_check_runs_after_a_shared_import_returns_and_reports_when_done",
            "the_end_of_an_imports_check_wakes_once_and_not_before",
            "the_background_heal_is_the_same_whatever_the_threads",
            "a_token_stopped_after_the_heals_stops_the_run",
            "parallel_curved_import_keeps_face_colours_and_exact_display_meshes",
        ],
        "kernel_import_session_and_threading_no_scx_step_analogue",
    );
    skips(
        cs,
        S,
        &[
            "repair_heals_a_hair_step_that_fails_the_check",
            "a_healed_part_keeps_its_regularization_protection",
            "the_instance_a_part_is_read_at_never_decides_its_heal",
            "repair_without_heal_first_is_the_repair_before_the_heal",
            "a_part_smlibs_check_fails_is_reported_at_import_by_name",
            "a_sliver_planar_face_passes_smlibs_check",
            // The wire's surface lies 0.2 % off its edges: no valid body to write.
            "a_coil_spring_wire_with_a_surface_off_its_edges_measures_the_wire_below_its_end_plane",
            // The short edge runs 1.5e-3 mm off its face, past the file's 1e-5 mm: the pin's
            // import keeps it; a made body's edge lies on its faces (88 `PT700`).
            "a_short_edge_on_a_spline_face_imports_closed_on_any_knot_range",
        ],
        "import_time_heal_and_repair_options_scx_step_import_only_checks",
    );
    skips(
        cs,
        S,
        &[
            "ap242_tessellated_part_keeps_assembly_placement",
            "an_invisibility_record_hides_its_styled_item_and_representation",
            "imported_bodies_take_features",
        ],
        "tessellated_style_and_feature_layers_not_in_scx_step",
    );
    spline_body_cases(cs);
    skips(
        cs,
        S,
        &[
            "a_closed_edge_off_its_curves_start_keeps_the_solids_volume",
            "edges_written_off_their_spline_face_carry_their_gap_as_their_tolerance",
            "a_patch_side_shrunk_within_its_vertexs_tolerance_is_a_pole_of_the_loop",
            "a_circle_edge_between_two_vertices_closer_than_the_tolerance_is_the_arc_between_them",
            "a_solid_with_edges_shorter_than_the_stated_tolerance_is_read_at_its_own",
            "nearly_round_spindle_torus_pin_end_in_halves_imports_whole",
            "knot_multiplicities_are_checked_before_they_are_expanded",
        ],
        "hand_written_part21_fragment_scx_step_writes_only_valid_bodies",
    );
    skips(
        cs,
        S,
        &[
            "a_surface_models_closed_shell_beside_a_sheet_is_a_solid_of_its_own",
            "an_open_shell_the_sewing_leaves_open_is_read_as_a_sheet_with_all_its_faces",
            "a_surface_model_with_an_edge_of_two_faces_still_imports_as_one_open_body",
            "a_face_no_shell_lists_is_a_one_face_sheet",
            "a_refused_solid_with_a_cavity_comes_in_as_surfaces",
            "assembly_cycles_are_bounded",
            "distinct_parts_convert_together_across_instances",
            "a_product_with_an_unmapped_shape_stays_in_the_import",
            // One-face and two-face sheets: the writer writes sheets, the round trip judges
            // solids only (88 PT700 as built).
            "periodic_knot_tube_faces_import_and_mesh",
            "explicit_outer_bound_crossing_a_closed_nurbs_seam_stays_trimmed",
        ],
        "sheet_models_and_hand_written_assembly_files_scx_step_writes_solids_only",
    );
}

fn all_cases() -> Vec<Case> {
    let mut cs = Vec::new();
    write_cases(&mut cs);
    export_cases(&mut cs);
    topology_cases(&mut cs);
    assembly_cases(&mut cs);
    step_in_cases(&mut cs);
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
fn step_replay_count() {
    let only = std::env::var("SCX_STEP_REPLAY_ONLY").ok();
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
                    .spawn_scoped(s, || (c.id.clone(), guarded(&*c.run)))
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
    println!("step replay: {} cases {tally:?}", rows.len());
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
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
