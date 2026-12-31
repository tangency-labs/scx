// Written for solidcorex. Apache-2.0.
//! AC1 (research 74): the CAD acid tests as recipes. Source: the CAD acid tests,
//! <https://github.com/theironchef/cad-acid-tests> (site
//! <https://theironchef.github.io/cad-acid-tests/>), Apache-2.0 per the owner's ruling of 11-30
//! (research 69 B6). Eleven tests, 72 stages, each stage re-built here from the prose and
//! dimensions of the repository's `TESTS.md`, and scored as the site scores it: the stages
//! passed before the first failure, each stage checked for time (300 s), the count of valid
//! closed solids, probe points inside or outside, and the volume where the test states one
//! (1e-5 relative; a change from the stage before; or a window). The volumes are our own
//! closed forms or quadratures of the exact shapes, worked from the dimensions;
//! `expected/values.py` of the repository is the cross-check, never the source.
//!
//! A stage scx has no operation for (acid-11's gear, driven motion and interference) fails
//! with a named refusal `lacks:<what>`, never a skip. The pin's column comes from the
//! repository's own solidcore harness (`solidcore/`, on `solidcore-ops`), built against the
//! pin: [`pin_input`] writes the input it reads (the probes of each stage, acid-2's outline,
//! acid-9's edge picks) and [`score_pin`] grades the lines it prints with the same checks.

#![allow(
    clippy::needless_pass_by_value,
    clippy::many_single_char_names,
    clippy::trivially_copy_pass_by_ref,
    clippy::type_complexity,
    clippy::format_push_string
)]

use core::f64::consts::{FRAC_PI_4, PI, SQRT_2};
use scx_brep::op::PlainCx;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_bodyq::{PointClass, classify_point, pick_at};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind, FaceId};
use scx_local::draft_faces;
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_make::{Screw, Span, block, cone, cylinder, extrude, screw, sphere, torus};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use scx_surface::blend::Section;
use scx_testkit::relations;

pub type Pt = [f64; 3];
type R<T> = Result<T, String>;

/// The site's limit on one stage.
pub const LIMIT: Duration = Duration::from_secs(300);
/// The site's tolerance on an exact volume, relative (values.py `EXACT_REL`).
pub const EXACT_REL: f64 = 1e-5;
/// The slack on a volume change, relative to the previous total (values.py `DELTA_SLACK_REL`).
pub const DELTA_SLACK_REL: f64 = 1e-6;
/// The area a round of radius r on a straight right-angled edge removes is `QR r²` per length.
const QR: f64 = 1.0 - PI / 4.0;
const DEG: f64 = PI / 180.0;

// ---------------------------------------------------------------------------------------
// The checks of a stage

/// A stage's volume check.
#[derive(Debug, Clone, Copy)]
pub enum Vol {
    /// The total, to [`EXACT_REL`].
    Exact(f64),
    /// The change from the previous stage's measured total lies in `[lo, hi]`.
    Delta(f64, f64),
    /// The total lies in `[lo, hi]`.
    Window(f64, f64),
}

/// What a stage must show (any part may be absent).
#[derive(Debug, Clone, Default)]
pub struct Check {
    pub bodies: Option<usize>,
    pub vol: Option<Vol>,
    pub solid_vol: Vec<f64>,
    pub inside: Vec<Pt>,
    pub outside: Vec<Pt>,
    /// Points within the coincidence of the boundary (scx's inclusive band, docs/09 §3):
    /// classified on.
    pub on: Vec<Pt>,
}

fn ck(bodies: usize) -> Check {
    Check {
        bodies: Some(bodies),
        ..Check::default()
    }
}

impl Check {
    fn v(mut self, v: Vol) -> Self {
        self.vol = Some(v);
        self
    }
    fn sv(mut self, v: f64) -> Self {
        self.solid_vol.push(v);
        self
    }
    fn i(mut self, p: &[Pt]) -> Self {
        self.inside.extend_from_slice(p);
        self
    }
    fn o(mut self, p: &[Pt]) -> Self {
        self.outside.extend_from_slice(p);
        self
    }
    fn on(mut self, p: &[Pt]) -> Self {
        self.on.extend_from_slice(p);
        self
    }
}

/// What one side measured after a stage.
#[derive(Debug, Clone, Default)]
pub struct Measured {
    pub bodies: usize,
    pub volume: f64,
    pub solid_volumes: Vec<f64>,
    /// "inside", "outside", "on" or a refusal, for `inside`, `outside` then `on`.
    pub probes: Vec<String>,
    /// Validity findings; empty when every body is a valid closed solid.
    pub invalid: Vec<String>,
}

/// Every finding of `check` on `m` (empty: the stage passes); `prev` is the previous total.
pub fn grade(check: &Check, m: &Measured, prev: Option<f64>) -> Vec<String> {
    let mut bad = m.invalid.clone();
    if let Some(n) = check.bodies
        && m.bodies != n
    {
        bad.push(format!("{} bodies, expected {n}", m.bodies));
    }
    match check.vol {
        Some(Vol::Exact(v)) if (m.volume - v).abs() > EXACT_REL * v.abs().max(1.0) => {
            bad.push(format!("volume {:.6}, expected {v:.6}", m.volume));
        }
        Some(Vol::Window(lo, hi)) if !(lo..=hi).contains(&m.volume) => {
            bad.push(format!("volume {:.6} outside [{lo:.6}, {hi:.6}]", m.volume));
        }
        Some(Vol::Delta(lo, hi)) => {
            if let Some(p) = prev {
                let s = DELTA_SLACK_REL * p.abs();
                let d = m.volume - p;
                if !(lo - s..=hi + s).contains(&d) {
                    bad.push(format!("volume change {d:.6} outside [{lo:.6}, {hi:.6}]"));
                }
            }
        }
        _ => {}
    }
    for sv in &check.solid_vol {
        if !m
            .solid_volumes
            .iter()
            .any(|b| (b - sv).abs() <= EXACT_REL * sv.max(1.0))
        {
            bad.push(format!("no solid of volume {sv:.6}"));
        }
    }
    let want = check
        .inside
        .iter()
        .map(|p| ("inside", p))
        .chain(check.outside.iter().map(|p| ("outside", p)))
        .chain(check.on.iter().map(|p| ("on", p)));
    for ((kind, p), got) in want.zip(&m.probes) {
        if got != kind {
            bad.push(format!("{p:?} should be {kind}, is {got}"));
        }
    }
    bad
}

// ---------------------------------------------------------------------------------------
// The model: the bodies of a test, built by scx

/// The bodies so far; `parts[0]` is the part the stages work on unless they say otherwise.
pub struct Model {
    pub parts: Vec<Brep>,
    pub doc: Document,
    stop: Arc<Stop>,
}

impl Model {
    fn new() -> Self {
        Self {
            parts: Vec::new(),
            doc: Document::default(),
            stop: Arc::new(Stop::new()),
        }
    }

    fn with_cx<T>(&self, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        // the stage's watchdog stop (a fresh one per stage, set by `run_test`)
        let stop: &Stop = &self.stop;
        let settings = Settings::new().with_budget(4_000_000_000);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&self.doc, &settings, &mut scratch, stop, &NoTrace);
        f(&mut cx)
    }

    fn part(&self, i: usize) -> R<&Brep> {
        self.parts.get(i).ok_or_else(|| format!("no part {i}"))
    }

    fn bool_with(&self, a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> R<Brep> {
        self.with_cx(|cx| boolean(a, b, op, cx))
            .map(|d| d.body)
            .map_err(|e| format!("{what}: boolean: {}", ename(&e)))
    }

    fn op(&mut self, i: usize, tool: &Brep, op: BooleanOp, what: &str) -> R<()> {
        let b = self.bool_with(self.part(i)?, tool, op, what)?;
        self.parts[i] = b;
        Ok(())
    }

    fn cut(&mut self, i: usize, tool: R<Brep>, what: &str) -> R<()> {
        self.op(i, &tool?, BooleanOp::Subtract, what)
    }

    fn join(&mut self, i: usize, tool: R<Brep>, what: &str) -> R<()> {
        self.op(i, &tool?, BooleanOp::Union, what)
    }

    fn edges_at(&self, i: usize, pts: &[Pt]) -> R<Vec<EdgeId>> {
        let mut out = Vec::new();
        for e in at(self.part(i)?, pts, EntityKind::Edge)? {
            match e {
                Entity::Edge(id) if !out.contains(&id) => out.push(id),
                Entity::Edge(_) => {}
                other => return Err(format!("pick: {other:?} is no edge")),
            }
        }
        Ok(out)
    }

    fn faces_at(&self, i: usize, pts: &[Pt]) -> R<Vec<FaceId>> {
        at(self.part(i)?, pts, EntityKind::Face)?
            .into_iter()
            .map(|e| match e {
                Entity::Face(f) => Ok(f),
                other => Err(format!("pick: {other:?} is no face")),
            })
            .collect()
    }

    fn blend(&mut self, i: usize, pts: &[Pt], size: &Size, section: Section, what: &str) -> R<()> {
        let edges = self.edges_at(i, pts)?;
        let ask = BlendAsk {
            edges,
            size: size.clone(),
            section,
        };
        let b = self
            .with_cx(|cx| {
                blend_with(self.part(i)?, &[ask], &BlendOptions::default(), cx)
                    .map_err(|e| ename(&e))
            })
            .map_err(|e| format!("{what}: blend: {e}"))?;
        self.parts[i] = b.done.body;
        Ok(())
    }

    fn round(&mut self, i: usize, pts: &[Pt], r: f64) -> R<()> {
        self.blend(i, pts, &Size::Radius(mm(r)), Section::Circle, "round")
    }

    fn chamfer(&mut self, i: usize, pts: &[Pt], d: f64) -> R<()> {
        self.blend(
            i,
            pts,
            &Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
            "chamfer",
        )
    }

    /// Hollows part `i` inward to `t`, the faces at `open` removed.
    fn shell_in(&mut self, i: usize, open: &[Pt], t: f64) -> R<()> {
        let faces = self.faces_at(i, open)?;
        let b = self
            .with_cx(|cx| {
                shell(self.part(i)?, &faces, mm(-t), Join::Extend, cx).map_err(|e| ename(&e))
            })
            .map_err(|e| format!("shell: {e}"))?;
        self.parts[i] = b.body;
        Ok(())
    }

    /// Drafts the faces at `pts` by `deg` about the plane z = `z0`, pull +z; positive turns
    /// the outward normal toward the pull (the face leans in going up).
    fn draft_z(&mut self, i: usize, pts: &[Pt], z0: f64, deg: f64) -> R<()> {
        let faces = self.faces_at(i, pts)?;
        let plane = Plane::new(frame([0.0, 0.0, z0], Z, X)?);
        let pull = UnitVec3::Z;
        let b = self
            .with_cx(|cx| {
                draft_faces(
                    self.part(i)?,
                    &faces,
                    &plane,
                    pull,
                    scx_local::DraftAngle::FromFace(deg * DEG),
                    cx,
                )
                .map_err(|e| ename(&e))
            })
            .map_err(|e| format!("draft: {e}"))?;
        self.parts[i] = b.body;
        Ok(())
    }

    /// Splits part `i` by the plane through `o` with normal `n`, keeping both sides: the back
    /// side stays at `i`, the front is pushed last.
    fn split(&mut self, i: usize, o: Pt, n: Pt) -> R<()> {
        let x = if n[2].abs() > 0.9 { X } else { Z };
        let f = frame(o, n, x)?;
        let half = 5000.0;
        let tool = block(
            &f.moved_by_local([-half, -half, 0.0]),
            [mm(2.0 * half); 3],
            &mut PlainCx::new().cx(&self.doc),
        )
        .map(|m| m.body)
        .map_err(|e| format!("split tool: {}", e.name()))?;
        let back = self.bool_with(self.part(i)?, &tool, BooleanOp::Subtract, "split")?;
        let front = self.bool_with(self.part(i)?, &tool, BooleanOp::Intersect, "split")?;
        self.parts[i] = back;
        self.parts.push(front);
        Ok(())
    }

    fn transform_all(&mut self, a: &Affine) -> R<()> {
        for b in &mut self.parts {
            *b = moved(b, a, &self.doc)?;
        }
        Ok(())
    }
}

fn moved(b: &Brep, a: &Affine, doc: &Document) -> R<Brep> {
    let mut d = b.edit();
    d.transform(a, doc)
        .map_err(|e| format!("transform: {}", ename(&e)))?;
    d.finish(doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("transform: finish: {}", ename(&u.cause)))
}

/// The error's chain of names (its debug form, numbers and punctuation dropped), short.
pub fn ename(e: &dyn core::fmt::Debug) -> String {
    let s = format!("{e:?}");
    let mut out: Vec<&str> = Vec::new();
    for w in s.split(|c: char| !c.is_alphanumeric() && c != '_') {
        if w.chars().next().is_some_and(char::is_uppercase) && !out.contains(&w) {
            out.push(w);
        }
        if out.len() == 6 {
            break;
        }
    }
    out.join(":")
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

const X: Pt = [1.0, 0.0, 0.0];
const Y: Pt = [0.0, 1.0, 0.0];
const Z: Pt = [0.0, 0.0, 1.0];

fn p3(p: Pt) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn v3(p: Pt) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn frame(o: Pt, z: Pt, x: Pt) -> R<Frame> {
    Frame::new(p3(o), v3(z), v3(x)).ok_or_else(|| "frame".to_string())
}

trait Local {
    fn moved_by_local(&self, d: Pt) -> Frame;
}

impl Local for Frame {
    /// The frame with its origin moved by `d` in its own axes.
    fn moved_by_local(&self, d: Pt) -> Frame {
        let (x, y, z) = (self.x().as_vec(), self.y().as_vec(), self.z().as_vec());
        let o = self.origin() + x * d[0] + y * d[1] + z * d[2];
        Frame::new(o, z, x).unwrap_or(*self)
    }
}

fn at(body: &Brep, pts: &[Pt], want: EntityKind) -> R<Vec<Entity>> {
    let q: Vec<_> = pts.iter().map(|p| p3(*p)).collect();
    let picked = pick_at(
        body,
        &q,
        want,
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("pick: {}", ename(&e)))?;
    picked
        .iter()
        .zip(pts)
        .map(|(v, p)| {
            v.first()
                .map(|h| h.entity)
                .ok_or_else(|| format!("pick: nothing at {p:?}"))
        })
        .collect()
}

fn made<T>(r: Result<scx_make::Made<T>, scx_make::MakeError>, what: &str) -> R<Brep> {
    r.map(|m| m.body)
        .map_err(|e| format!("{what}: {}", e.name()))
}

fn bx(o: Pt, s: Pt) -> R<Brep> {
    made(
        block(
            &frame(o, Z, X)?,
            s.map(mm),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "block",
    )
}

fn bx_c(c: Pt, s: Pt) -> R<Brep> {
    bx([c[0] - s[0] / 2.0, c[1] - s[1] / 2.0, c[2] - s[2] / 2.0], s)
}

/// The cylinder of radius `r` from `base` along `dir` for `h`.
fn cyl(base: Pt, dir: Pt, r: f64, h: f64) -> R<Brep> {
    let x = if dir[2].abs() > 0.9 { X } else { Z };
    made(
        cylinder(
            &frame(base, dir, x)?,
            mm(r),
            mm(h),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "cylinder",
    )
}

fn zcyl(base: Pt, r: f64, h: f64) -> R<Brep> {
    cyl(base, Z, r, h)
}

fn ball(c: Pt, r: f64) -> R<Brep> {
    made(
        sphere(
            &frame(c, Z, X)?,
            mm(r),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "sphere",
    )
}

fn polar(r: f64, deg: f64, z: f64) -> Pt {
    [r * (deg * DEG).cos(), r * (deg * DEG).sin(), z]
}

fn mv(d: Pt) -> Affine {
    Affine::translation(v3(d))
}

// ---------------------------------------------------------------------------------------
// The tests

pub struct Stage {
    pub build: Box<dyn Fn(&mut Model) -> R<()>>,
    pub check: Check,
}

pub struct Test {
    pub id: &'static str,
    pub name: &'static str,
    pub stages: Vec<Stage>,
}

fn st(check: Check, f: impl Fn(&mut Model) -> R<()> + 'static) -> Stage {
    Stage {
        build: Box::new(f),
        check,
    }
}

fn half_torus(c: Pt, major: f64, minor: f64) -> R<Brep> {
    let doc = Document::default();
    let t = made(
        torus(
            &frame(c, Z, X)?,
            mm(major),
            mm(minor),
            &mut PlainCx::new().cx(&doc),
        ),
        "torus",
    )?;
    let k = major + minor + 10.0;
    let cutter = bx([c[0] - k, c[1] - k, c[2] - k], [2.0 * k, 2.0 * k, k])?;
    let m = Model::new();
    m.bool_with(&t, &cutter, BooleanOp::Subtract, "half torus")
}

fn acid1() -> Vec<Stage> {
    let t1 = PI * PI * 30.0 * 64.0;
    let bxp = (30.0f64 * 30.0 - 0.95001 * 0.95001).sqrt();
    let c15 = polar(30.0, 15.0, 7.7);
    vec![
        st(
            ck(1)
                .v(Vol::Exact(t1))
                .i(&[[30.0, 0.0, 4.0]])
                .o(&[[30.0, 0.0, -0.5]]),
            |m| {
                m.parts.push(half_torus([0.0; 3], 30.0, 8.0)?);
                Ok(())
            },
        ),
        st(
            ck(1)
                .v(Vol::Exact(t1 + PI * 0.95 * 0.95 * 1.9))
                .i(&[[bxp, 0.95001, -1.0]]),
            move |m| m.join(0, zcyl([bxp, 0.95001, -1.9], 0.95, 1.9), "boss"),
        ),
        st(
            ck(1)
                .v(Vol::Delta(-PI * 0.49 * 4.0, -1e-6))
                .i(&[[0.0, 36.5, 0.5]])
                .o(&[[0.0, 38.1, 0.5]]),
            |m| m.cut(0, zcyl([0.0, 38.0, -1.0], 0.7, 4.0), "notch"),
        ),
        st(
            ck(1)
                .v(Vol::Delta(-QR * 0.64 * 2.0 * PI * 60.0 * 1.5, -1e-6))
                .o(&[[-37.9, 0.0, 0.05]]),
            |m| {
                m.round(
                    0,
                    &[[-38.0, 0.0, 0.0], [0.0, 37.3, 0.0], [-22.0, 0.0, 0.0]],
                    0.8,
                )
            },
        ),
        st(
            ck(1)
                .v(Vol::Window(3900.0, 4600.0))
                .i(&[[-30.0, 0.0, 7.7]])
                .o(&[[-30.0, 0.0, 4.0]]),
            move |m| m.shell_in(0, &[[bxp, 0.95001, -1.9]], 0.6),
        ),
        st(ck(1).v(Vol::Delta(-30.0, -3.0)).o(&[c15]), |m| {
            for k in 0..12 {
                m.cut(
                    0,
                    zcyl(polar(30.0, 15.0 + 30.0 * f64::from(k), -20.0), 0.5, 40.0),
                    "hole",
                )?;
            }
            Ok(())
        }),
        st(
            ck(2)
                .v(Vol::Delta(0.0, 0.0))
                .i(&[[-36.6, 0.0, 3.9], [-36.6, 0.0, 4.1]]),
            |m| m.split(0, [0.0, 0.0, 4.0], Z),
        ),
        st(
            ck(2)
                .v(Vol::Delta(0.0, 0.0))
                .i(&[[9970.0, 0.0, 7.7]])
                .o(&[[9970.0, 0.0, 4.0]]),
            |m| m.transform_all(&mv([10000.0, 0.0, 0.0])),
        ),
    ]
}

// ------------------------------------------------- acid-2's outline: the periodic C2 spline

pub const SPLINE_PTS: [[f64; 2]; 8] = [
    [60.0, 0.0],
    [42.0, 30.0],
    [0.0, 40.0],
    [-42.0, 30.0],
    [-60.0, 0.0],
    [-42.0, -28.0],
    [0.0, -35.0],
    [42.0, -28.0],
];

/// The C2 periodic cubic through [`SPLINE_PTS`] by chord length, as Bézier segments, and the
/// chord lengths. The slopes `d` solve, at each point, the continuity of the second derivative
/// of the Hermite pieces: `h_i d_{i-1} + 2 (h_{i-1} + h_i) d_i + h_{i-1} d_{i+1} =
/// 3 (h_i Δ_{i-1} / h_{i-1} + h_{i-1} Δ_i / h_i)`, a cyclic system solved by elimination.
pub fn spline() -> (Vec<[[f64; 2]; 4]>, Vec<f64>) {
    let p = SPLINE_PTS;
    let n = p.len();
    let dist = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
    let h: Vec<f64> = (0..n).map(|i| dist(p[(i + 1) % n], p[i])).collect();
    let mut d = [[0.0f64; 2]; 8];
    for k in 0..2 {
        let mut m = vec![vec![0.0f64; n + 1]; n];
        for i in 0..n {
            let ip = (i + n - 1) % n;
            let (hp, hn) = (h[ip], h[i]);
            m[i][ip] += hn;
            m[i][i] += 2.0 * (hp + hn);
            m[i][(i + 1) % n] += hp;
            m[i][n] =
                3.0 * (hn * (p[i][k] - p[ip][k]) / hp + hp * (p[(i + 1) % n][k] - p[i][k]) / hn);
        }
        for c in 0..n {
            for r in 0..n {
                if r != c {
                    let f = m[r][c] / m[c][c];
                    let row_c = m[c].clone();
                    for (x, y) in m[r].iter_mut().zip(row_c) {
                        *x -= f * y;
                    }
                }
            }
        }
        for i in 0..n {
            d[i][k] = m[i][n] / m[i][i];
        }
    }
    let segs = (0..n)
        .map(|i| {
            let j = (i + 1) % n;
            let (a, b, hh) = (p[i], p[j], h[i]);
            [
                a,
                [a[0] + hh * d[i][0] / 3.0, a[1] + hh * d[i][1] / 3.0],
                [b[0] - hh * d[j][0] / 3.0, b[1] - hh * d[j][1] / 3.0],
                b,
            ]
        })
        .collect();
    (segs, h)
}

fn bez(s: &[[f64; 2]; 4], t: f64) -> [f64; 2] {
    let u = 1.0 - t;
    let w = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    [0, 1].map(|k| (0..4).map(|i| w[i] * s[i][k]).sum())
}

fn bez_d(s: &[[f64; 2]; 4], t: f64) -> [f64; 2] {
    let u = 1.0 - t;
    [0, 1].map(|k| {
        3.0 * (u * u * (s[1][k] - s[0][k])
            + 2.0 * u * t * (s[2][k] - s[1][k])
            + t * t * (s[3][k] - s[2][k]))
    })
}

/// The area the outline encloses, by Green's theorem: the integrand is a polynomial of
/// degree 5 on each segment, which Gauss-Legendre of 16 nodes integrates exactly.
pub fn spline_area() -> f64 {
    let (segs, _) = spline();
    segs.iter()
        .map(|s| {
            gauss(
                |t| {
                    let (p, d) = (bez(s, t), bez_d(s, t));
                    0.5 * (p[0] * d[1] - p[1] * d[0])
                },
                0.0,
                1.0,
                1,
            )
        })
        .sum()
}

fn outline_region(scale: f64) -> R<Region> {
    let (segs, _) = spline();
    let q = |a: [f64; 2]| Point2::new(a[0] * scale, a[1] * scale);
    let s: Vec<Segment> = segs
        .iter()
        .map(|b| Segment::Cubic {
            start: q(b[0]),
            c1: q(b[1]),
            c2: q(b[2]),
            end: q(b[3]),
        })
        .collect();
    Region::new(s, vec![], Document::default().resolution())
        .map_err(|e| format!("region: {}", ename(&e)))
}

/// Points on the outline's segments at their middles, at height `z`, scaled.
fn outline_mids(z: f64) -> Vec<Pt> {
    spline()
        .0
        .iter()
        .map(|s| {
            let p = bez(s, 0.5);
            [p[0], p[1], z]
        })
        .collect()
}

fn acid2_stages() -> Vec<Stage> {
    let area = spline_area();
    vec![
        st(
            ck(1)
                .v(Vol::Window(25.0 * area * 0.995, 25.0 * area * 1.005))
                .i(&[[0.0, 0.0, 12.5], [59.9, 0.0, 12.5]])
                .o(&[[60.1, 0.0, 12.5], [54.85, 16.9, 12.5]]),
            |m| {
                let r = outline_region(1.0)?;
                let b = made(
                    extrude(
                        &r,
                        &frame([0.0; 3], Z, X)?,
                        Span::new(mm(0.0), mm(25.0)),
                        &mut PlainCx::new().cx(&m.doc),
                    ),
                    "extrude",
                )?;
                m.parts.push(b);
                Ok(())
            },
        ),
        st(ck(1).i(&[[57.0, 0.0, 22.0]]).o(&[[59.9, 0.0, 24.9]]), |m| {
            m.round(0, &outline_mids(25.0), 3.0)
        }),
        st(ck(1).i(&[[30.0, 12.0, 34.0], [-30.0, -12.0, 34.0]]), |m| {
            for (x, y) in [(30.0, 12.0), (-30.0, 12.0), (30.0, -12.0), (-30.0, -12.0)] {
                m.join(0, zcyl([x, y, 25.0 - 1.0], 3.0, 11.0), "cylinder")?;
            }
            Ok(())
        }),
        st(ck(1).i(&[[60.5, 0.0, 20.0]]), |m| {
            m.draft_z(0, &outline_mids(10.0), 0.0, -3.0)
        }),
        st(
            ck(1)
                .i(&[[0.0, 0.0, 24.0], [30.0, 12.0, 34.0]])
                .o(&[[0.0, 0.0, 10.0]]),
            |m| m.shell_in(0, &[[0.0, 0.0, 0.0]], 1.5),
        ),
        st(ck(1).o(&[[30.0, 12.0, 30.0], [-30.0, -12.0, 24.0]]), |m| {
            for (x, y) in [(30.0, 12.0), (-30.0, 12.0), (30.0, -12.0), (-30.0, -12.0)] {
                m.cut(0, zcyl([x, y, -1.0], 2.0, 40.0), "hole")?;
            }
            Ok(())
        }),
        st(
            ck(2).i(&[[130.0, 0.0, 24.0]]).o(&[[130.0, 12.0, 30.0]]),
            |m| {
                let a = Affine::reflection(p3([80.0, 0.0, 0.0]), v3(X)).map_err(|e| ename(&e))?;
                let b = moved(m.part(0)?, &a, &m.doc)?;
                m.parts.push(b);
                Ok(())
            },
        ),
        st(ck(1).i(&[[80.0, 0.0, 2.5]]), |m| {
            m.join(0, bx([55.0, -5.0, 0.0], [50.0, 10.0, 5.0]), "bar")?;
            let other = m.parts.pop().ok_or("no mirror")?;
            m.op(0, &other, BooleanOp::Union, "join")
        }),
    ]
}

/// The ISO M6x1 basic internal thread as a screw of its groove profile about (40, 30): the
/// groove between the minor radius 2.3 and the major radius 3.0, its flanks at 30°, 15 turns.
fn m6_thread() -> R<Brep> {
    let tan30 = (30.0 * DEG).tan();
    let (r_in, r_out) = (2.3, 3.0);
    let w_out = 1.0 / 16.0;
    let w_in = w_out + (r_out - r_in) * tan30;
    let z0 = 15.0 + w_in;
    let q = |r: f64, dz: f64| Point2::new(r, z0 + dz);
    let pts = [
        q(r_in, -w_in),
        q(r_out, -w_out),
        q(r_out, w_out),
        q(r_in, w_in),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution())
        .map_err(|e| format!("region: {}", ename(&e)))?;
    // the profile in the frame's (x, y) = (radius, height); the screw turns about its y
    let f = frame([40.0, 30.0, 0.0], [0.0, -1.0, 0.0], X)?;
    let motion = Screw {
        pitch: 1.0,
        turns: 15.0,
        law: vec![],
    };
    made(
        screw(
            &region,
            &f,
            scx_make::ScrewAxis::of(&f),
            &motion,
            &mut PlainCx::new().cx(&doc),
        ),
        "thread",
    )
}

fn acid3() -> Vec<Stage> {
    let minor = 4.917 / 2.0;
    let hole = PI * 1.25 * 1.25;
    let top = [
        [40.0, 0.0, 30.0],
        [80.0, 30.0, 30.0],
        [40.0, 60.0, 30.0],
        [0.0, 30.0, 30.0],
        [1.50001, 1.5, 30.0],
        [0.000005, 0.0, 30.0],
    ];
    vec![
        st(ck(1).v(Vol::Exact(144_000.0)), |m| {
            m.parts.push(bx([0.0; 3], [80.0, 60.0, 30.0])?);
            Ok(())
        }),
        st(
            ck(1).v(Vol::Exact(144_108.0)).i(&[[20.0, 20.0, 31.0]]),
            |m| {
                for i in 0..3 {
                    for j in 0..2 {
                        let c = [20.0 + 20.0 * f64::from(i), 20.0 + 20.0 * f64::from(j), 31.0];
                        m.join(0, bx_c(c, [3.0, 3.0, 2.0]), "pad")?;
                    }
                }
                Ok(())
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(-PI * 9.0 * 20.0, -PI * minor * minor * 20.0))
                .o(&[[40.0, 30.0, 25.0], [40.0, 30.0, 12.0]]),
            move |m| {
                m.cut(0, zcyl([40.0, 30.0, 10.0], minor, 20.0), "hole")?;
                m.cut(0, m6_thread(), "thread")
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(
                    -8.0 * hole * 10.0 - 2.0 * hole * 2.0,
                    -8.0 * hole * 10.0,
                ))
                .o(&[[52.0, 30.0, 25.0]]),
            |m| {
                for k in 0..8 {
                    let c = polar(12.0, 45.0 * f64::from(k), 20.0);
                    m.cut(
                        0,
                        zcyl([40.0 + c[0], 30.0 + c[1], 20.0], 1.25, 12.0),
                        "hole",
                    )?;
                }
                Ok(())
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(-PI * 2.25 / 2.0 * 4.0, -PI * 2.25 / 2.0 * 4.0))
                .i(&[[0.005, 0.5, 29.0]])
                .o(&[[1.5, 0.5, 29.0]]),
            |m| m.cut(0, zcyl([1.50001, 0.0, 26.0], 1.5, 6.0), "notch"),
        ),
        st(
            ck(1)
                .v(Vol::Window(17_000.0, 24_000.0))
                .i(&[[0.6, 10.0, 10.0]])
                .o(&[[10.0, 10.0, 10.0]]),
            |m| m.shell_in(0, &[], 1.2),
        ),
        st(
            ck(1)
                .v(Vol::Delta(-QR * 0.25 * 280.0 * 1.1, -1e-4))
                .o(&[[79.95, 59.95, 29.95]]),
            move |m| m.round(0, &top, 0.5),
        ),
    ]
}

/// The area of the lens of two circles of radius `r` whose centres are `d` apart.
fn circle_lens(r: f64, d: f64) -> f64 {
    if d >= 2.0 * r {
        return 0.0;
    }
    2.0 * r * r * (d / (2.0 * r)).acos() - d / 2.0 * (4.0 * r * r - d * d).sqrt()
}

fn acid4() -> Vec<Stage> {
    let r = 9.0f64;
    // three bores of radius r through a 40 cube: the Steinmetz tricylinder counted once
    let tri =
        3.0 * PI * r * r * 40.0 - 3.0 * (16.0 / 3.0) * r.powi(3) + 8.0 * (2.0 - SQRT_2) * r.powi(3);
    let cyls = 2.0 * PI * 25.0 * 60.0 - circle_lens(5.0, 9.99999) * 60.0;
    let h = 1e-5;
    let cap = PI * h * h * (3.0 * 5.0 - h) / 3.0;
    let mut mids = Vec::new();
    for a in [-20.0, 20.0] {
        for b in [-20.0, 20.0] {
            mids.extend([[a, b, 0.0], [a, 0.0, b], [0.0, a, b]]);
        }
    }
    vec![
        st(ck(1).v(Vol::Exact(64_000.0)), |m| {
            m.parts.push(bx_c([0.0; 3], [40.0; 3])?);
            Ok(())
        }),
        st(
            ck(1)
                .v(Vol::Exact(64_000.0 - tri))
                .o(&[[0.0; 3], [15.0, 0.0, 0.0]]),
            |m| {
                m.cut(0, cyl([-30.0, 0.0, 0.0], X, 9.0, 60.0), "x bore")?;
                m.cut(0, cyl([0.0, -30.0, 0.0], Y, 9.0, 60.0), "y bore")?;
                m.cut(0, cyl([0.0, 0.0, -30.0], Z, 9.0, 60.0), "z bore")
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(-4.0 * PI * 16.0 * 40.0, -2000.0))
                .o(&[[10.0, 10.0, 0.0], [15.0, 10.0, 0.0]]),
            |m| {
                for y in [-10.0, 10.0] {
                    m.cut(0, cyl([-30.0, y, 0.0], X, 4.0, 60.0), "x hole")?;
                }
                for x in [-10.0, 10.0] {
                    m.cut(0, cyl([x, -30.0, 0.00001], Y, 4.0, 60.0), "y hole")?;
                }
                Ok(())
            },
        ),
        st(ck(2).sv(cyls).i(&[[30.0, 0.0, 0.0]]), |m| {
            let a = zcyl([26.0, 0.0, -30.0], 5.0, 60.0)?;
            let b = zcyl([35.99999, 0.0, -30.0], 5.0, 60.0)?;
            let u = m.bool_with(&a, &b, BooleanOp::Union, "cylinders")?;
            m.parts.push(u);
            Ok(())
        }),
        st(
            ck(2)
                .sv(cyls + 4.0 / 3.0 * PI * 125.0 - cap)
                .i(&[[26.0, 0.0, 39.0]]),
            |m| m.join(1, ball([26.0, 0.0, 34.99999], 5.0), "sphere"),
        ),
        st(
            ck(2)
                .v(Vol::Delta(-QR * 4.0 * 40.0 * 12.0, -QR * 4.0 * 36.0 * 12.0))
                .o(&[[19.9, 19.9, 0.0]]),
            move |m| m.round(0, &mids, 2.0),
        ),
    ]
}

fn acid5() -> Vec<Stage> {
    let shell5 = 0.4 * (2.0 * 30.0 * 10.0 + 2.0 * 20.0 * 10.0 + 30.0 * 20.0);
    let (x0, y0, z0) = (1000.0, 1000.0, 1000.0);
    let verts = [
        [x0, y0],
        [x0 + 30.0, y0],
        [x0, y0 + 20.0],
        [x0 + 30.0, y0 + 20.0],
    ];
    let r = 1.3;
    let s = r * (1.0 - FRAC_PI_4.cos());
    let mut top: Vec<Pt> = vec![
        [x0 + 15.0, y0, z0 + 10.0],
        [x0 + 15.0, y0 + 20.0, z0 + 10.0],
        [x0, y0 + 10.0, z0 + 10.0],
        [x0 + 30.0, y0 + 10.0, z0 + 10.0],
    ];
    for v in verts {
        let sx = if v[0] > x0 { -s } else { s };
        let sy = if v[1] > y0 { -s } else { s };
        top.push([v[0] + sx, v[1] + sy, z0 + 10.0]);
    }
    vec![
        st(ck(1).v(Vol::Exact(6000.0)), |m| {
            m.parts.push(bx([1000.0; 3], [30.0, 20.0, 10.0])?);
            Ok(())
        }),
        st(
            ck(1)
                .v(Vol::Exact(6000.0 - 4.0 * QR * 1.69 * 10.0))
                .o(&[[1000.05, 1000.05, 1005.0]]),
            move |m| {
                let pts: Vec<Pt> = verts.iter().map(|v| [v[0], v[1], 1005.0]).collect();
                m.round(0, &pts, 1.3)
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(
                    -QR * 1.29 * 1.29 * 100.0,
                    -QR * 1.29 * 1.29 * (2.0 * 27.4 + 2.0 * 17.4) * 0.8,
                ))
                .o(&[[1015.0, 1000.05, 1009.95]]),
            move |m| m.round(0, &top, 1.29),
        ),
        st(ck(1).v(Vol::Delta(-1e-3, 0.0)), |m| {
            m.chamfer(0, &[[1015.0, 1000.0, 1000.0]], 0.00002)
        }),
        st(ck(1).v(Vol::Delta(-1e-3, 0.0)), |m| {
            m.round(0, &[[1000.0, 1010.0, 1000.0]], 0.000025)
        }),
        st(
            ck(1)
                .v(Vol::Window(shell5 * 0.85, shell5 * 1.05))
                .i(&[[1015.0, 1019.8, 1005.0]])
                .o(&[[1015.0, 1010.0, 1005.0]]),
            |m| m.shell_in(0, &[[1015.0, 1010.0, 1000.0]], 0.4),
        ),
    ]
}

fn acid6() -> Vec<Stage> {
    let z0 = 499.99975;
    let hcap = 500.0 - z0;
    let cap = PI * hcap * hcap * (3.0 * 500.0 - hcap) / 3.0;
    let sph = 4.0 / 3.0 * PI * 500.0f64.powi(3) - cap;
    let ring = PI * PI * 500.0 * 0.25;
    let r1 = 0.5 - 1000.0 * (0.02 * DEG).tan();
    let needle = PI * 1000.0 / 3.0 * (0.25 + 0.5 * r1 + r1 * r1);
    vec![
        st(
            ck(1)
                .v(Vol::Exact(sph))
                .i(&[[0.0, 0.0, 499.99]])
                .o(&[[0.0, 0.0, 500.01]]),
            move |m| {
                let s = ball([0.0; 3], 500.0)?;
                let top = bx([-600.0, -600.0, z0], [1200.0, 1200.0, 200.0])?;
                let b = m.bool_with(&s, &top, BooleanOp::Subtract, "flat")?;
                m.parts.push(b);
                Ok(())
            },
        ),
        st(
            ck(1).i(&[[0.0, 0.0, 500.05]]).o(&[[0.07, 0.0, 500.05]]),
            move |m| m.join(0, zcyl([0.0, 0.0, z0], 0.06, 0.12), "needle tip"),
        ),
        st(ck(2).sv(ring).i(&[[500.0, 0.0, 600.25]]), |m| {
            m.parts.push(half_torus([0.0, 0.0, 600.0], 500.0, 0.5)?);
            Ok(())
        }),
        st(
            ck(2).i(&[[500.0, 0.0, 600.47]]).o(&[[500.0, 0.0, 600.25]]),
            |m| m.shell_in(1, &[], 0.06),
        ),
        st(
            ck(3)
                .sv(needle)
                .i(&[[0.0, 0.0, -1100.0]])
                .o(&[[0.3, 0.0, -700.0]]),
            |m| {
                m.parts.push(zcyl([0.0, 0.0, -1600.0], 0.5, 1000.0)?);
                m.draft_z(2, &[[0.5, 0.0, -1100.0]], -1600.0, 0.02)
            },
        ),
        st(ck(2).i(&[[0.0, 0.0, -550.0]]), |m| {
            m.join(0, zcyl([0.0, 0.0, -600.0], 0.4, 200.0), "rod")?;
            let needle = m.parts.remove(2);
            m.op(0, &needle, BooleanOp::Union, "needle")
        }),
    ]
}

/// The overlap area of circles of radii `big` and `r` whose centres are `d` apart.
fn circles_overlap(big: f64, r: f64, d: f64) -> f64 {
    if d >= big + r {
        return 0.0;
    }
    if d <= (big - r).abs() {
        return PI * big.min(r).powi(2);
    }
    let a = r * r * ((d * d + r * r - big * big) / (2.0 * d * r)).acos();
    let b = big * big * ((d * d + big * big - r * r) / (2.0 * d * big)).acos();
    let c = 0.5 * ((-d + r + big) * (d + r - big) * (d - r + big) * (d + r + big)).sqrt();
    a + b - c
}

fn acid7() -> Vec<Stage> {
    let cone_v = PI * 200.0 / 3.0 * (100.0f64 * 100.0 + 100.0 * 40.0 + 40.0 * 40.0);
    let t18 = (18.0 * DEG).tan();
    let r7 = move |z: f64| 100.0 - z * t18;
    // the drafted frustum (a cubic in z: exact) less the six holes' parts inside it
    let drafted = gauss(|z| PI * r7(z).powi(2), 0.0, 200.0, 4)
        - 6.0 * gauss(|z| circles_overlap(r7(z), 5.0, 32.0), 150.0, 200.0, 400);
    let rt = r7(200.0);
    let rim =
        rt * (2.0 * PI - 12.0 * ((32.0f64 * 32.0 + rt * rt - 25.0) / (2.0 * 32.0 * rt)).acos());
    let holes =
        6.0 * 5.0 * (2.0 * PI - 2.0 * ((rt * rt - 32.0 * 32.0 - 25.0) / (2.0 * 32.0 * 5.0)).acos());
    // a round on a 108-degree edge removes this times r² per length
    let r108 = 1.0 / (54.0 * DEG).tan() - (PI - 108.0 * DEG) / 2.0;
    let taper = (60.0f64 / 200.0).atan() / DEG;
    let mut rim_pts = Vec::new();
    for k in 0..6 {
        rim_pts.push(polar(rt, 30.0 + 60.0 * f64::from(k), 200.0));
    }
    for k in 0..6 {
        rim_pts.push(polar(27.0, 60.0 * f64::from(k), 200.0));
    }
    vec![
        st(ck(1).v(Vol::Exact(cone_v)), |m| {
            m.parts.push(made(
                cone(
                    &frame([0.0; 3], Z, X)?,
                    [mm(100.0), mm(40.0)],
                    mm(200.0),
                    &mut PlainCx::new().cx(&m.doc),
                ),
                "cone",
            )?);
            Ok(())
        }),
        st(
            ck(1)
                .v(Vol::Exact(cone_v - 6.0 * PI * 25.0 * 50.0))
                .o(&[[32.0, 0.0, 190.0]]),
            |m| {
                for k in 0..6 {
                    m.cut(
                        0,
                        zcyl(polar(32.0, 60.0 * f64::from(k), 150.0), 5.0, 51.0),
                        "hole",
                    )?;
                }
                Ok(())
            },
        ),
        // scx's draft of a cone turns it from its own taper (scx-local draft docs)
        st(
            ck(1)
                .v(Vol::Exact(drafted))
                .i(&[[30.0, 10.0, 100.0], [35.5, 0.0, 140.0]])
                .o(&[[36.0, 0.0, 195.0], [36.0, 0.0, 199.0]]),
            move |m| m.draft_z(0, &[[70.0, 0.0, 100.0]], 0.0, 18.0 - taper),
        ),
        st(
            ck(1)
                .v(Vol::Delta(
                    -QR * 0.25 * (rim + holes) * 1.1,
                    -r108 * 0.25 * (rim + holes) * 0.8,
                ))
                .o(&[[35.0, 4.95, 199.95]]),
            move |m| m.round(0, &rim_pts, 0.5),
        ),
        st(ck(1).o(&[[0.0, 0.0, 40.0]]), |m| {
            m.cut(0, zcyl([0.0, 0.0, -1.0], 60.0, 81.0), "pocket")
        }),
        st(ck(1).i(&[[0.0, 0.0, 199.0]]).o(&[[0.0, 0.0, 150.0]]), |m| {
            m.shell_in(0, &[[80.0, 0.0, 0.0]], 2.0)
        }),
    ]
}

/// The ring of 24 radial holes at height `z`, one tool (the instances are disjoint).
fn hole_ring(z: f64) -> R<Brep> {
    let m = Model::new();
    let mut acc: Option<Brep> = None;
    for k in 0..24 {
        let a = 15.0 * f64::from(k) * DEG;
        let c = cyl(
            [50.0 * a.cos(), 50.0 * a.sin(), z],
            [-a.cos(), -a.sin(), 0.0],
            3.0,
            20.0,
        )?;
        acc = Some(match acc {
            None => c,
            Some(b) => m.bool_with(&b, &c, BooleanOp::Union, "pattern")?,
        });
    }
    acc.ok_or_else(|| "empty pattern".to_string())
}

fn acid8() -> Vec<Stage> {
    let hole = PI * 9.0 * 20.0;
    vec![
        st(ck(1).v(Vol::Exact(PI * 2500.0 * 120.0)), |m| {
            m.parts.push(zcyl([0.0; 3], 50.0, 120.0)?);
            Ok(())
        }),
        st(
            ck(1)
                .v(Vol::Delta(-24.0 * hole, -24.0 * hole * 0.99))
                .o(&[[40.0, 0.0, 20.0]]),
            |m| m.cut(0, hole_ring(20.0), "circular pattern"),
        ),
        st(
            ck(1)
                .v(Vol::Delta(-96.0 * hole, -96.0 * hole * 0.99))
                .o(&[[40.0, 0.0, 100.0]]),
            |m| {
                for k in 1..5 {
                    m.cut(0, hole_ring(20.0 + 20.0 * f64::from(k)), "linear pattern")?;
                }
                Ok(())
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(7.0 * PI * 12.0, 7.0 * PI * 12.0))
                .i(&[[30.0, 0.0, 122.0]]),
            |m| {
                for k in 0..7 {
                    m.join(
                        0,
                        zcyl(polar(30.0, 15.0 * f64::from(k), 120.0), 2.0, 3.0),
                        "boss",
                    )?;
                }
                Ok(())
            },
        ),
        st(ck(1).i(&[[49.0, 0.0, 50.0]]).o(&[[0.0, 0.0, 60.0]]), |m| {
            m.shell_in(0, &[], 2.0)
        }),
        st(ck(2).v(Vol::Delta(0.0, 0.0)), |m| {
            m.split(0, [0.0, 0.0, 61.0], Z)
        }),
        st(ck(3), |m| {
            // the split pushed the upper body (the plane's front) last
            let a = Affine::reflection(p3([0.0, 0.0, 140.0]), v3(Z)).map_err(|e| ename(&e))?;
            let b = moved(m.part(1)?, &a, &m.doc)?;
            m.parts.push(b);
            Ok(())
        }),
    ]
}

/// acid-9's loft section at height z: the corners move straight from the bottom square's to
/// the top square's, 45 degrees further round.
pub fn tower_section(z: f64) -> [[f64; 2]; 4] {
    let t = z / 100.0;
    let ra = 20.0 * SQRT_2;
    core::array::from_fn(|i| {
        let a = (45.0 + 90.0 * i as f64) * DEG;
        let b = (90.0 + 90.0 * i as f64) * DEG;
        [
            (1.0 - t) * ra * a.cos() + t * ra * b.cos(),
            (1.0 - t) * ra * a.sin() + t * ra * b.sin(),
        ]
    })
}

fn shoelace(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
        .abs()
        / 2.0
}

/// The signed area of the triangle (origin, a, b) within the disc of radius r at the origin.
fn seg_circle(a: [f64; 2], b: [f64; 2], r: f64) -> f64 {
    let sector = |p: [f64; 2], q: [f64; 2]| {
        0.5 * r * r * (p[0] * q[1] - p[1] * q[0]).atan2(p[0] * q[0] + p[1] * q[1])
    };
    let tri = |p: [f64; 2], q: [f64; 2]| 0.5 * (p[0] * q[1] - p[1] * q[0]);
    let d = [b[0] - a[0], b[1] - a[1]];
    let aa = d[0] * d[0] + d[1] * d[1];
    let bb = 2.0 * (a[0] * d[0] + a[1] * d[1]);
    let cc = a[0] * a[0] + a[1] * a[1] - r * r;
    let disc = bb * bb - 4.0 * aa * cc;
    let (ina, inb) = (cc <= 0.0, b[0] * b[0] + b[1] * b[1] <= r * r);
    if disc <= 0.0 {
        return sector(a, b);
    }
    let s = disc.sqrt();
    let (t1, t2) = ((-bb - s) / (2.0 * aa), (-bb + s) / (2.0 * aa));
    let at_t = |t: f64| [a[0] + t * d[0], a[1] + t * d[1]];
    match (ina, inb) {
        (true, true) => tri(a, b),
        (true, false) => tri(a, at_t(t2)) + sector(at_t(t2), b),
        (false, true) => sector(a, at_t(t1)) + tri(at_t(t1), b),
        _ if 0.0 < t1 && t1 < 1.0 && 0.0 < t2 && t2 < 1.0 => {
            sector(a, at_t(t1)) + tri(at_t(t1), at_t(t2)) + sector(at_t(t2), b)
        }
        _ => sector(a, b),
    }
}

fn polygon_disc_area(p: &[[f64; 2]], r: f64) -> f64 {
    let n = p.len();
    (0..n)
        .map(|i| seg_circle(p[i], p[(i + 1) % n], r))
        .sum::<f64>()
        .abs()
}

/// A point at height z toward the section's first corner, at radius `rad`.
fn along9(z: f64, rad: f64) -> Pt {
    let c = tower_section(z)[0];
    let a = c[1].atan2(c[0]);
    [rad * a.cos(), rad * a.sin(), z]
}

/// A point on each edge where the sphere (radius 55 about (0, 0, 50)) meets a twisted face:
/// on each face near each end corner, at the bottom and the top, found by bisection.
pub fn tower_edges() -> Vec<Pt> {
    let mut out = Vec::new();
    for j in 0..4 {
        for s in [0.15, 0.85] {
            let at = |z: f64| {
                let q = tower_section(z);
                let (a, b) = (q[j], q[(j + 1) % 4]);
                [(1.0 - s) * a[0] + s * b[0], (1.0 - s) * a[1] + s * b[1], z]
            };
            let f = |z: f64| {
                let p = at(z);
                (p[0] * p[0] + p[1] * p[1] + (p[2] - 50.0).powi(2)).sqrt() - 55.0
            };
            for (mut lo, mut hi) in [(0.0, 50.0), (100.0, 50.0)] {
                if f(lo) <= 0.0 {
                    continue;
                }
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if f(mid) > 0.0 { lo = mid } else { hi = mid }
                }
                out.push(at(0.5 * (lo + hi)));
            }
        }
    }
    out
}

fn acid9() -> Vec<Stage> {
    let bore = 36.94 / 2.0;
    let loft_v = gauss(|z| shoelace(&tower_section(z)), 0.0, 100.0, 1);
    let cut9 = loft_v - PI * bore * bore * 100.0;
    let sph9 = gauss(
        |z| {
            polygon_disc_area(
                &tower_section(z),
                (55.0f64 * 55.0 - (z - 50.0).powi(2)).sqrt(),
            )
        },
        0.0,
        100.0,
        400,
    ) - PI * bore * bore * 100.0;
    vec![
        st(
            ck(1)
                .v(Vol::Exact(loft_v))
                .i(&[along9(10.0, 23.0), along9(50.0, 26.0)])
                .o(&[along9(50.0, 26.3)]),
            |m| {
                let sec = |z: f64| -> R<LoftSection> {
                    let q = tower_section(z);
                    let segs = (0..4)
                        .map(|i| {
                            let (a, b) = (q[i], q[(i + 1) % 4]);
                            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
                        })
                        .collect();
                    Ok(LoftSection::new(frame([0.0, 0.0, z], Z, X)?, segs))
                };
                let b = loft(
                    &[sec(0.0)?, sec(100.0)?],
                    &Loft::new(LoftRules::as_saved()),
                    &mut PlainCx::new().cx(&m.doc),
                )
                .map(|r| r.body)
                .map_err(|e| format!("loft: {}", ename(&e)))?;
                m.parts.push(b);
                Ok(())
            },
        ),
        st(
            ck(1)
                .v(Vol::Exact(cut9))
                .i(&[along9(10.0, 23.0)])
                .o(&[[0.0, 0.0, 50.0], [0.0, 18.4, 50.0]]),
            move |m| m.cut(0, zcyl([0.0, 0.0, -1.0], bore, 102.0), "bore"),
        ),
        st(
            ck(1)
                .v(Vol::Exact(sph9))
                .i(&[along9(10.0, 23.0)])
                .o(&[[19.9, 19.9, 0.1]]),
            |m| {
                m.op(
                    0,
                    &ball([0.0, 0.0, 50.0], 55.0)?,
                    BooleanOp::Intersect,
                    "sphere",
                )
            },
        ),
        st(ck(1).v(Vol::Delta(-60.0, -0.05)), |m| {
            m.round(0, &tower_edges(), 1.0)
        }),
        st(
            ck(1).i(&[along9(10.0, 27.0)]).o(&[along9(10.0, 23.0)]),
            |m| m.shell_in(0, &[[0.0, 22.0, 100.0]], 1.0),
        ),
        st(ck(2).v(Vol::Delta(0.0, 0.0)), |m| {
            m.split(0, [0.0; 3], [FRAC_PI_4.cos(), -FRAC_PI_4.sin(), 0.0])
        }),
    ]
}

fn acid10() -> Vec<Stage> {
    let h: f64 = 2e-5;
    let seg = 100.0 * (1.0 - h / 10.0).acos() - (10.0 - h) * (20.0 * h - h * h).sqrt();
    let cap = PI * h * h * (45.0 - h) / 3.0;
    let v2 = 125_000.0 + PI * 100.0 * 50.0 - seg * 50.0;
    let v3 = v2 + 4.0 / 3.0 * PI * 15.0f64.powi(3) - cap;
    let (fx, fy) = (1e6, 1e6);
    vec![
        st(ck(1).v(Vol::Exact(125_000.0)), |m| {
            m.parts.push(bx([0.0; 3], [50.0; 3])?);
            Ok(())
        }),
        st(
            ck(1)
                .v(Vol::Exact(v2))
                .i(&[[25.0, 25.0, 55.0], [25.0, 25.0, 50.000_005]]),
            |m| m.join(0, cyl([0.0, 25.0, 59.99998], X, 10.0, 50.0), "cylinder"),
        ),
        st(
            ck(1)
                .v(Vol::Exact(v3))
                .i(&[[79.0, 25.0, 25.0], [50.000_005, 25.0, 25.0]]),
            |m| m.join(0, ball([64.99998, 25.0, 25.0], 15.0), "sphere"),
        ),
        // The groove is two zones deep, so no y is more than a zone from both its planes:
        // the probes at y = h / 2 lie exactly the zone from the nearest face and are on by
        // scx's inclusive coincidence (docs/09 §3; the 12-21 PF6233 ruling); points 1.01e-5
        // from every face are in or out. Volume: the groove takes 10 x 50 x h (the site's
        // relative tolerance cannot see 0.01 here; the probe 9.9e-6 off the groove's floor,
        // outside, and the one 3.01e-5 deep, inside, hold the floor in place).
        st(
            ck(1)
                .v(Vol::Exact(v3 - 10.0 * 50.0 * h))
                .i(&[
                    [25.0, 2.0 * h, 25.0],
                    [15.0, 1.01e-5, 25.0],
                    [25.0, 3.01e-5, 25.0],
                ])
                .o(&[[25.0, 9.9e-6, 25.0]])
                .on(&[[15.0, h / 2.0, 25.0], [25.0, h / 2.0, 25.0]]),
            move |m| m.cut(0, bx([20.0, -1.0, -1.0], [10.0, 1.0 + h, 52.0]), "groove"),
        ),
        st(
            ck(1)
                .v(Vol::Delta(-4.0 * QR * 25.0 * 50.0, -4.0 * QR * 25.0 * 50.0))
                .o(&[[0.1, 0.1, 25.0]]),
            |m| {
                let pts = [
                    [0.0, 0.0, 25.0],
                    [50.0, 0.0, 25.0],
                    [0.0, 50.0, 25.0],
                    [50.0, 50.0, 25.0],
                ];
                m.round(0, &pts, 5.0)
            },
        ),
        st(
            ck(1)
                .v(Vol::Delta(0.0, 0.0))
                .i(&[
                    [fx + 25.0, fy + 2.0 * h, 25.0],
                    [fx + 79.0, fy + 25.0, 25.0],
                ])
                .o(&[[fx + 25.0, fy + h / 2.0, 25.0], [fx + 0.1, fy + 0.1, 25.0]]),
            move |m| m.transform_all(&mv([fx, fy, 0.0])),
        ),
    ]
}

/// The first `n` stages of `stages` built into a fresh model: its part.
fn part_of(stages: Vec<Stage>, n: usize) -> R<Brep> {
    let mut m = Model::new();
    for s in stages.iter().take(n) {
        (s.build)(&mut m)?;
    }
    m.parts
        .into_iter()
        .next()
        .ok_or_else(|| "no part".to_string())
}

fn acid11() -> Vec<Stage> {
    let lacks = |what: &'static str| move |_: &mut Model| -> R<()> { Err(format!("lacks:{what}")) };
    vec![
        st(ck(1).i(&[[-40.0, 0.0, 11.0], [0.0, 0.0, 5.0]]), |m| {
            m.parts.push(bx([-80.0, -50.0, 0.0], [160.0, 100.0, 10.0])?);
            m.join(0, zcyl([-40.0, 0.0, 9.0], 3.0, 3.0), "pin")?;
            m.join(0, zcyl([13.5, 0.0, 9.0], 3.0, 3.0), "pin")
        }),
        st(ck(2).i(&[[-10.0, 0.0, 34.0], [-70.0, 0.0, 34.0]]), |m| {
            let ring = part_of(acid1(), 3)?;
            let ring = moved(&ring, &mv([-40.0, 0.0, 30.0]), &m.doc)?;
            m.parts.push(ring);
            Ok(())
        }),
        st(ck(3).i(&[[15.5, 0.0, 33.0]]).o(&[[13.5, 0.0, 33.0]]), |m| {
            let cam = part_of(acid2_stages(), 3)?;
            let s = Affine::uniform_scaling(Point3::ORIGIN, 0.25).map_err(|e| ename(&e))?;
            let cam = moved(&cam, &s, &m.doc)?;
            let axle = zcyl([0.0, 0.0, -1.0], 1.0, 20.0)?;
            let cam = m.bool_with(&cam, &axle, BooleanOp::Subtract, "axle")?;
            let cam = moved(&cam, &mv([13.5, 0.0, 30.0]), &m.doc)?;
            m.parts.push(cam);
            Ok(())
        }),
        st(
            Check::default(),
            lacks("assembly-gear: no joints or gear constraints in scx"),
        ),
        st(
            Check::default(),
            lacks("assembly-motion: no driven assembly motion in scx"),
        ),
        st(
            Check::default(),
            lacks("assembly-interference: no assembly interference check in scx"),
        ),
    ]
}

pub fn tests() -> Vec<Test> {
    vec![
        Test {
            id: "acid-1",
            name: "Seamstress",
            stages: acid1(),
        },
        Test {
            id: "acid-2",
            name: "Spline bracelet",
            stages: acid2_stages(),
        },
        Test {
            id: "acid-3",
            name: "Hollow clockwork",
            stages: acid3(),
        },
        Test {
            id: "acid-4",
            name: "Crossfire",
            stages: acid4(),
        },
        Test {
            id: "acid-5",
            name: "Corner cascade",
            stages: acid5(),
        },
        Test {
            id: "acid-6",
            name: "Needle and planet",
            stages: acid6(),
        },
        Test {
            id: "acid-7",
            name: "Volcano",
            stages: acid7(),
        },
        Test {
            id: "acid-8",
            name: "Lattice drum",
            stages: acid8(),
        },
        Test {
            id: "acid-9",
            name: "Twisted tower",
            stages: acid9(),
        },
        Test {
            id: "acid-10",
            name: "Near misses",
            stages: acid10(),
        },
        Test {
            id: "acid-11",
            name: "Orrery",
            stages: acid11(),
        },
    ]
}

// ---------------------------------------------------------------------------------------
// Quadrature

/// Composite Gauss-Legendre of 16 nodes on `pieces` equal pieces of `[a, b]` (nodes by Newton
/// on the Legendre polynomial).
pub fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, pieces: usize) -> f64 {
    const N: usize = 16;
    let mut xs = [0.0; N];
    let mut ws = [0.0; N];
    for i in 0..N {
        let mut x = (PI * (i as f64 + 0.75) / (N as f64 + 0.5)).cos();
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=N {
                let kf = k as f64;
                (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
            }
            dp = N as f64 * (x * p1 - p0) / (x * x - 1.0);
            x -= p1 / dp;
        }
        xs[i] = x;
        ws[i] = 2.0 / ((1.0 - x * x) * dp * dp);
    }
    let hw = (b - a) / pieces as f64;
    (0..pieces)
        .map(|j| {
            let lo = a + j as f64 * hw;
            xs.iter()
                .zip(ws)
                .map(|(x, w)| w * f(lo + (x + 1.0) * hw / 2.0))
                .sum::<f64>()
                * hw
                / 2.0
        })
        .sum()
}

// ---------------------------------------------------------------------------------------
// Running and measuring

/// What scx measures of `parts`, the probes classified against every part. `call` names the
/// call running, for the report when the measuring runs past its limit; `stop` ends the
/// classifications then.
pub fn measure(parts: &[Brep], check: &Check, stop: &Stop, call: &Mutex<String>) -> Measured {
    let note = |what: String| {
        if let Ok(mut c) = call.lock() {
            *c = what;
        }
    };
    let mut out = Measured::default();
    for (i, b) in parts.iter().enumerate() {
        if std::env::var_os("ACID_TIMES").is_some() {
            let doc = Document::default();
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let st = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &st, &NoTrace);
            let t = Instant::now();
            let f = scx_check::check(b, &mut cx, scx_check::Scope::Import).map(|f| f.list.len());
            eprintln!(
                "    check part {i}: {:.2}s {f:?}",
                t.elapsed().as_secs_f64()
            );
            let t = Instant::now();
            let c = scx_check::contract(b, &mut cx, scx_check::Contacts::Radial).is_ok();
            eprintln!(
                "    contract part {i}: {:.2}s {c}",
                t.elapsed().as_secs_f64()
            );
        }
        note(format!("relations::valid(part {i})"));
        let t = Instant::now();
        let v = relations::valid(b);
        if std::env::var_os("ACID_TIMES").is_some() {
            eprintln!(
                "    valid part {i}: {:.2}s {}",
                t.elapsed().as_secs_f64(),
                v.is_ok()
            );
        }
        note(format!("relations::measure(part {i}) (mass after valid)"));
        let t = Instant::now();
        let r = relations::measure(b);
        if std::env::var_os("ACID_TIMES").is_some() {
            eprintln!("    measure part {i}: {:.2}s", t.elapsed().as_secs_f64());
        }
        match r {
            Ok(ms) => {
                out.bodies += ms.solids;
                out.volume += ms.volume;
                out.solid_volumes.push(ms.volume);
            }
            Err(e) => {
                out.bodies += b.regions().filter(|r| r.is_solid()).count();
                out.invalid.push(format!("part {i}: {}", short(&e)));
            }
        }
    }
    for p in check.inside.iter().chain(&check.outside).chain(&check.on) {
        let mut class = "outside".to_string();
        for (i, b) in parts.iter().enumerate() {
            note(format!("classify_point({p:?}, part {i})"));
            match classify_point(b, p3(*p), &mut Budget::unlimited(), stop) {
                Ok(PointClass::In(r)) if b.regions().any(|x| x.id() == r && x.is_solid()) => {
                    class = "inside".to_string();
                }
                Ok(PointClass::On(_)) if class == "outside" => class = "on".to_string(),
                Ok(_) => {}
                Err(e) => class = format!("refused ({})", ename(&e)),
            }
            if class == "inside" {
                break;
            }
        }
        out.probes.push(class);
    }
    out
}

/// [`measure`] on its own thread under the limit: `Err` names the call still running when
/// the limit passed (the thread is left to finish or stop; the runner moves on).
fn measure_timed(m: &Model, check: &Check) -> Result<Measured, String> {
    let parts = m.parts.clone();
    let check = check.clone();
    let stop = Arc::new(Stop::new());
    let call = Arc::new(Mutex::new(String::new()));
    let (tx, rx) = std::sync::mpsc::channel();
    let (stop2, call2) = (Arc::clone(&stop), Arc::clone(&call));
    std::thread::spawn(move || {
        let r = catch_unwind(AssertUnwindSafe(|| measure(&parts, &check, &stop2, &call2)))
            .unwrap_or_else(|_| Measured {
                invalid: vec!["measure panic".into()],
                ..Measured::default()
            });
        let _ = tx.send(r);
    });
    rx.recv_timeout(LIMIT).map_err(|_| {
        stop.set();
        call.lock().map_or_default(|c| c.clone())
    })
}

fn short(s: &str) -> String {
    s.chars().take(160).collect()
}

/// One stage's outcome.
#[derive(Debug, Clone)]
pub struct StageOut {
    pub stage: usize,
    pub secs: f64,
    /// Empty: passed. Else the refusal (`refused: ...`), `timeout` or the failed checks.
    pub bad: Vec<String>,
    pub volume: Option<f64>,
}

/// Builds `test` stage by stage, grading each, until the first failure.
pub fn run_test(test: &Test) -> Vec<StageOut> {
    let mut m = Model::new();
    let mut prev: Option<f64> = None;
    let mut out = Vec::new();
    for (i, s) in test.stages.iter().enumerate() {
        let stop = Arc::new(Stop::new());
        m.stop = Arc::clone(&stop);
        let t0 = Instant::now();
        let built = std::thread::scope(|sc| {
            let (tx, rx) = std::sync::mpsc::channel::<()>();
            let dog = sc.spawn(move || {
                if rx.recv_timeout(LIMIT).is_err() {
                    stop.set();
                }
            });
            let r = catch_unwind(AssertUnwindSafe(|| (s.build)(&mut m)))
                .unwrap_or_else(|_| Err("panic".to_string()));
            if std::env::var_os("ACID_TIMES").is_some() {
                eprintln!("    build s{}: {:.2}s", i + 1, t0.elapsed().as_secs_f64());
            }
            let _ = tx.send(());
            let _ = dog.join();
            r
        });
        let secs = t0.elapsed().as_secs_f64();
        let mut so = StageOut {
            stage: i + 1,
            secs,
            bad: Vec::new(),
            volume: None,
        };
        match built {
            Err(e) if secs >= LIMIT.as_secs_f64() => so.bad.push(format!("timeout ({e})")),
            Err(e) => so.bad.push(format!("refused: {e}")),
            Ok(()) if secs > LIMIT.as_secs_f64() => so.bad.push("timeout".to_string()),
            Ok(()) => match measure_timed(&m, &s.check) {
                Ok(meas) => {
                    so.bad = grade(&s.check, &meas, prev);
                    so.volume = Some(meas.volume);
                    prev = Some(meas.volume);
                }
                Err(call) => so.bad.push(format!("timeout in measuring: {call}")),
            },
        }
        so.secs = t0.elapsed().as_secs_f64();
        let failed = !so.bad.is_empty();
        out.push(so);
        if failed {
            break;
        }
    }
    out
}

// ---------------------------------------------------------------------------------------
// The pin's column, through the repository's harness

fn json_pt(p: &Pt) -> String {
    format!("[{:?},{:?},{:?}]", p[0], p[1], p[2])
}

/// The harness's input for `test`: the probes of each stage (inside then outside), acid-2's
/// outline as Bézier segments with its chord lengths, acid-9's edge picks.
pub fn pin_input(test: &Test) -> String {
    let probes: Vec<String> = test
        .stages
        .iter()
        .map(|s| {
            let v: Vec<String> = s
                .check
                .inside
                .iter()
                .chain(&s.check.outside)
                .chain(&s.check.on)
                .map(json_pt)
                .collect();
            format!("[{}]", v.join(","))
        })
        .collect();
    let mut out = format!(
        "{{\"test\":\"{}\",\"probes\":[{}]",
        test.id,
        probes.join(",")
    );
    if matches!(test.id, "acid-2" | "acid-11") {
        let (segs, h) = spline();
        let s: Vec<String> = segs
            .iter()
            .map(|b| {
                let q: Vec<String> = b
                    .iter()
                    .map(|p| format!("[{:?},{:?}]", p[0], p[1]))
                    .collect();
                format!("[{}]", q.join(","))
            })
            .collect();
        let h: Vec<String> = h.iter().map(|x| format!("{x:?}")).collect();
        out += &format!(
            ",\"spline\":[{}],\"spline_h\":[{}]",
            s.join(","),
            h.join(",")
        );
    }
    if test.id == "acid-9" {
        let e: Vec<String> = tower_edges().iter().map(json_pt).collect();
        out += &format!(",\"tower_edges\":[{}]", e.join(","));
    }
    out + "}"
}

fn field<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let k = format!("\"{key}\":");
    let at = line.find(&k)? + k.len();
    Some(&line[at..])
}

fn num(line: &str, key: &str) -> Option<f64> {
    let s = field(line, key)?;
    let end = s.find([',', '}', ']']).unwrap_or(s.len());
    s[..end].trim().parse().ok()
}

fn list<'a>(line: &'a str, key: &str) -> Vec<&'a str> {
    let Some(s) = field(line, key) else {
        return Vec::new();
    };
    let Some(end) = s.find(']') else {
        return Vec::new();
    };
    s[1..end]
        .split(',')
        .map(|x| x.trim().trim_matches('"'))
        .filter(|x| !x.is_empty())
        .collect()
}

/// Grades the harness's output lines for `test` (one JSON object per stage) with the same
/// checks as scx's: the stages up to and including the first failure.
pub fn score_pin(test: &Test, lines: &str) -> Vec<StageOut> {
    let mut out = Vec::new();
    let mut prev = None;
    let mut seen = 0;
    for line in lines.lines().filter(|l| l.contains("\"stage\"")) {
        let Some(n) = num(line, "stage") else {
            continue;
        };
        let n = n as usize;
        seen = n;
        let secs = num(line, "seconds").unwrap_or(0.0);
        let mut so = StageOut {
            stage: n,
            secs,
            bad: Vec::new(),
            volume: None,
        };
        if let Some(why) = field(line, "not_run") {
            so.bad.push(format!(
                "refused: not run: {}",
                short(why.trim_matches(|c| c == '"' || c == '}'))
            ));
        } else if line.contains("\"ok\":false") {
            let e = field(line, "error").unwrap_or("?");
            so.bad.push(format!(
                "refused: {}",
                short(e.trim_matches(|c| c == '"' || c == '}'))
            ));
        } else if secs > LIMIT.as_secs_f64() {
            so.bad.push("timeout".to_string());
        } else if let Some(check) = test.stages.get(n - 1).map(|s| &s.check) {
            let mut meas = Measured {
                bodies: num(line, "bodies").unwrap_or(0.0) as usize,
                volume: num(line, "volume_mm3").unwrap_or(f64::NAN),
                solid_volumes: list(line, "solid_volumes")
                    .iter()
                    .filter_map(|x| x.parse().ok())
                    .collect(),
                probes: list(line, "probes")
                    .iter()
                    .map(|x| (*x).to_string())
                    .collect(),
                invalid: Vec::new(),
            };
            if line.contains("\"closed\":false") {
                meas.invalid.push("not a closed solid".into());
            }
            if line.contains("\"check_valid\":false") {
                let notes = field(line, "notes").unwrap_or("");
                meas.invalid
                    .push(format!("fails the kernel's check {}", short(notes)));
            }
            so.bad = grade(check, &meas, prev);
            so.volume = Some(meas.volume);
            prev = Some(meas.volume);
        }
        let failed = !so.bad.is_empty();
        out.push(so);
        if failed {
            return out;
        }
    }
    if seen < test.stages.len() {
        out.push(StageOut {
            stage: seen + 1,
            secs: 0.0,
            bad: vec!["harness stopped (timeout or crash)".to_string()],
            volume: None,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The outline is closed, C1 at every join and C2: the closed forms behind the window.
    #[test]
    fn spline_joins_smoothly() {
        let (segs, _) = spline();
        for i in 0..segs.len() {
            let (a, b) = (&segs[i], &segs[(i + 1) % segs.len()]);
            assert_eq!(a[3], b[0]);
            let (da, db) = (bez_d(a, 1.0), bez_d(b, 0.0));
            assert!(da[0] * db[1] - da[1] * db[0] < 1e-6 * da[0].hypot(da[1]) * db[0].hypot(db[1]));
        }
        // the area lies between the inscribed polygon's and a loose bound
        let poly = shoelace(&SPLINE_PTS);
        let a = spline_area();
        assert!(a > poly && a < poly * 1.2, "{a} {poly}");
    }

    /// The quadratures agree with exact values where both exist.
    #[test]
    fn quadratures_exact() {
        let g = gauss(|z| PI * (100.0 - z * 0.3).powi(2), 0.0, 200.0, 1);
        let c = PI * 200.0 / 3.0 * (100.0f64 * 100.0 + 100.0 * 40.0 + 40.0 * 40.0);
        assert!((g - c).abs() < 1e-9 * c);
        // a square of half-width 1 inside a disc of radius 2: all of it
        let sq = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
        assert!((polygon_disc_area(&sq, 2.0) - 4.0).abs() < 1e-12);
        // a big square around a unit disc: the disc
        let big = sq.map(|p| [p[0] * 5.0, p[1] * 5.0]);
        assert!((polygon_disc_area(&big, 1.0) - PI).abs() < 1e-12);
        assert!((circles_overlap(10.0, 1.0, 3.0) - PI).abs() < 1e-12);
    }

    /// Each sphere-face edge point lies on the sphere and on its twisted face.
    #[test]
    fn tower_edge_points() {
        let e = tower_edges();
        assert_eq!(e.len(), 16);
        for p in e {
            let r = (p[0] * p[0] + p[1] * p[1] + (p[2] - 50.0).powi(2)).sqrt();
            assert!((r - 55.0).abs() < 1e-9);
        }
    }
}
