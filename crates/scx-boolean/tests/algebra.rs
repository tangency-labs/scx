// Written for solidcorex. Apache-2.0.
//! The Boolean algebra suite (BO10, 75 §8.1): the laws a Boolean must keep, asserted on the
//! testkit's placed primitives and on coaxial collars, and judged without the pin.
//!
//! An expression ([`E`]) over a pool of parts is built twice: as bodies, through the public
//! [`boolean`], and as a membership oracle (`scx_testkit::csg`). Two expressions are
//! equivalent ([`equiv`]) when, for each, the body
//! - passes `scx_check::contract` (an empty body excepted),
//! - has the same volume and area (`scx_mass`, to 1e-9 relative plus the Estimates' errors,
//!   plus what its trims' records state, [`stated_allowance`]),
//! - has the same count of solid regions and of shells, and
//! - classifies [`POINTS`] seeded points as the oracle of its own expression does wherever
//!   the oracle is certain (outside the band, `2 C` from every boundary).
//!
//! A law is asserted only where every Boolean it uses is built: a case where one answers
//! `Unsupported` is counted and printed (run with `--no-capture`), so the suite measures
//! coverage as well. Any other error is a failure of the case.
//!
//! A case that fails today is listed in [`KNOWN`] with its cause; the sweep skips it and its
//! own `#[ignore = "BO10b: ..."]` test keeps it in the suite for `BO10b` to fix.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stdout,
    clippy::too_many_lines
)]

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::sync::Mutex;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::hash::mix;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::analytic::Frame as TFrame;
use scx_testkit::csg::{Csg, Side, box_points};
use scx_testkit::recipe::{Part, Shape, frame_at, frame_turned};

/// Seeded points per judged body.
const POINTS: usize = 1000;
/// The document's coincidence (the default resolution), as the points' band.
const C: f64 = 1e-5;
/// Relative agreement of volumes and areas.
const REL: f64 = 1e-9;

// ---------------------------------------------------------------------------------------
// Parts and expressions

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(f: &TFrame) -> Frame {
    Frame::new(
        Point3::new(f.origin[0], f.origin[1], f.origin[2]),
        Vec3::new(f.z[0], f.z[1], f.z[2]),
        Vec3::new(f.x[0], f.x[1], f.x[2]),
    )
    .unwrap()
}

fn operand(p: &Part, doc: Document) -> Brep {
    let f = frame(&p.frame);
    match &p.shape {
        Shape::Block { size } => {
            scx_testkit::bodies::made::block(&f, size.map(mm), &doc).map(|m| m.body)
        }
        Shape::Cylinder { radius, height } => {
            scx_testkit::bodies::made::cylinder(&f, mm(*radius), mm(*height), &doc).map(|m| m.body)
        }
        Shape::Cone { radii, height } => {
            scx_testkit::bodies::made::cone(&f, radii.map(mm), mm(*height), &doc).map(|m| m.body)
        }
        Shape::Sphere { radius } => {
            scx_testkit::bodies::made::sphere(&f, mm(*radius), &doc).map(|m| m.body)
        }
        Shape::Torus { major, minor } => {
            scx_testkit::bodies::made::torus(&f, mm(*major), mm(*minor), &doc).map(|m| m.body)
        }
        Shape::Extrusion { .. } => panic!("no algebra case extrudes a profile"),
    }
    .unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Part {
    Part {
        frame: frame_at(o),
        shape: Shape::Block { size },
    }
}

/// A cylinder on the x axis from `x0` to `x1` about `(y, z) = (0, 0)`: the frame's axes are
/// exact (`z` along x), so its faces meet a block's exactly.
fn collar(x0: f64, x1: f64, radius: f64) -> Part {
    Part {
        frame: TFrame {
            origin: [x0, 0.0, 0.0],
            x: [0.0, 1.0, 0.0],
            y: [0.0, 0.0, 1.0],
            z: [1.0, 0.0, 0.0],
        },
        shape: Shape::Cylinder {
            radius,
            height: x1 - x0,
        },
    }
}

/// A Boolean expression over parts.
#[derive(Clone, Debug)]
enum E {
    P(usize),
    U(Box<E>, Box<E>),
    I(Box<E>, Box<E>),
    D(Box<E>, Box<E>),
}

fn p(i: usize) -> E {
    E::P(i)
}
fn u(a: E, b: E) -> E {
    E::U(Box::new(a), Box::new(b))
}
fn i(a: E, b: E) -> E {
    E::I(Box::new(a), Box::new(b))
}
fn d(a: E, b: E) -> E {
    E::D(Box::new(a), Box::new(b))
}

/// What building an expression came to.
enum Built {
    Body(Brep),
    /// A Boolean answered `Unsupported`, by name.
    Unsupported(&'static str),
    /// Any other error.
    Failed(String),
}

fn run_op(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn eval(parts: &[Part], e: &E) -> Built {
    let (a, b, op) = match e {
        E::P(k) => return Built::Body(operand(&parts[*k], Document::default())),
        E::U(a, b) => (a, b, BooleanOp::Union),
        E::I(a, b) => (a, b, BooleanOp::Intersect),
        E::D(a, b) => (a, b, BooleanOp::Subtract),
    };
    let (x, y) = match (eval(parts, a), eval(parts, b)) {
        (Built::Body(x), Built::Body(y)) => (x, y),
        (Built::Failed(m), _) | (_, Built::Failed(m)) => return Built::Failed(m),
        (Built::Unsupported(n), _) | (_, Built::Unsupported(n)) => return Built::Unsupported(n),
    };
    match run_op(&x, &y, op) {
        Ok(body) => Built::Body(body),
        Err(e @ BooleanError::Unsupported(_)) => Built::Unsupported(e.name()),
        Err(e) => Built::Failed(format!("{op:?}: {e:?}")),
    }
}

fn csg(parts: &[Part], e: &E) -> Csg {
    match e {
        E::P(k) => parts[*k].csg().unwrap(),
        E::U(a, b) => csg(parts, a).union(csg(parts, b)),
        E::I(a, b) => csg(parts, a).intersection(csg(parts, b)),
        E::D(a, b) => csg(parts, a).difference(csg(parts, b)),
    }
}

// ---------------------------------------------------------------------------------------
// Judging a body

/// What a judged body is, to compare with another.
#[derive(Debug, Clone, Copy)]
struct Measure {
    volume: f64,
    volume_err: f64,
    area: f64,
    area_err: f64,
    regions: usize,
    shells: usize,
}

fn estimate(
    b: &Brep,
    f: fn(
        &Brep,
        scx_mass::RelAccuracy,
        &mut Scratch,
        &mut Budget,
        &Stop,
    ) -> Result<scx_mass::Estimate, scx_mass::MassError>,
) -> Result<scx_mass::Estimate, String> {
    let a = scx_mass::RelAccuracy::new(REL).unwrap();
    f(
        b,
        a,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("mass: {e:?}"))
}

/// Judge `body` against the oracle `tree` alone: the contract, the measure and the points.
/// Every point is judged; a typed `Unsupported` from the classifier is a skip, as a
/// Boolean's is: the law is not judged.
fn judge(body: &Brep, tree: &Csg, seed: u64) -> Result<Measure, Verdict> {
    let doc = Document::default();
    let empty = body.faces().len() == 0;
    let (regions, shells) = {
        let solid: Vec<_> = body.regions().filter(|r| r.is_solid()).collect();
        (
            solid.len(),
            solid.iter().map(|r| r.shells().count()).sum::<usize>(),
        )
    };
    let m = if empty {
        Measure {
            volume: 0.0,
            volume_err: 0.0,
            area: 0.0,
            area_err: 0.0,
            regions,
            shells,
        }
    } else {
        // The contract, the volume and the area read the body alone and do not depend on one
        // another, so they run side by side (XT12a): the verdict is read in the order
        // contract, volume, area, so it is the same one as when they ran in turn. The
        // contract keeps its place on this thread; the points follow it.
        let (proved, v, a) = std::thread::scope(|s| {
            let v = s.spawn(|| estimate(body, scx_mass::volume));
            let a = s.spawn(|| estimate(body, scx_mass::area));
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let proved = scx_check::contract(body, &mut cx, Contacts::Radial);
            (
                proved.map(|p| p.volume()),
                v.join().unwrap_or_else(|e| std::panic::resume_unwind(e)),
                a.join().unwrap_or_else(|e| std::panic::resume_unwind(e)),
            )
        });
        let certified = match proved {
            Ok(c) => Some(c),
            // Where the contract's volume enclosure still cannot settle a sign beside a
            // traced edge of many spans (73 §25.5; 75 §13.85e settles the suite's cases),
            // the body is judged on by its measure and points.
            Err(scx_check::ContractError::Mass(scx_mass::MassError::Unsupported(
                scx_mass::MassUnsupported::SignUndecided { .. },
            ))) => None,
            Err(e) => return Err(Verdict::Fail(format!("contract: {e:?}"))),
        };
        let v = v.map_err(Verdict::Fail)?;
        let a = a.map_err(Verdict::Fail)?;
        // The estimate within its error meets the volume the contract certified (XT12g):
        // the true volume is in both, so two that miss each other are a defect. Free: the
        // contract reached its enclosure proving the signs.
        if let Some(c) = certified
            && (v.value + v.error < c.lo || v.value - v.error > c.hi)
        {
            return Err(Verdict::Fail(format!(
                "volume {} (error {}) outside the contract's certified [{}, {}]",
                v.value, v.error, c.lo, c.hi
            )));
        }
        let (stated_volume, stated_area) = stated_allowance(body)?;
        Measure {
            volume: v.value,
            volume_err: v.error + stated_volume,
            area: a.value,
            area_err: a.error + stated_area,
            regions,
            shells,
        }
    };
    if let Some((lo, hi)) = tree.bounds() {
        let (mut wrong, mut asked) = (None, 0);
        for q in box_points(lo, hi, 0.1, POINTS, seed) {
            let truth = tree.side(q, 2.0 * C);
            if truth == Side::Band {
                continue;
            }
            asked += 1;
            let solid = if empty {
                false
            } else {
                match classify_point(
                    body,
                    Point3::new(q[0], q[1], q[2]),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                ) {
                    Ok(PointClass::In(r)) => body.region(r).is_some_and(scx_brep::Region::is_solid),
                    // Within coincidence of the result's boundary, where the oracle is
                    // certain 2 C clear of its own: a different boundary.
                    Ok(PointClass::On(_)) => {
                        wrong.get_or_insert_with(|| {
                            format!("{q:?}: on the result, oracle {truth:?}")
                        });
                        continue;
                    }
                    Ok(_) => continue,
                    Err(e) if e.kind() == ErrorKind::Unsupported => {
                        return Err(Verdict::Skip("classify_unsupported"));
                    }
                    Err(e) => {
                        wrong.get_or_insert_with(|| format!("{q:?}: classify {e}"));
                        continue;
                    }
                }
            };
            if solid != (truth == Side::In) {
                wrong.get_or_insert_with(|| format!("{q:?}: body solid {solid}, oracle {truth:?}"));
            }
        }
        if let Some(w) = wrong {
            return Err(Verdict::Fail(format!("points ({asked} certain): {w}")));
        }
    }
    Ok(m)
}

/// What `body`'s trim records state, as `(volume, area)` (`QK3c`; one rule with `BO40a`'s
/// Sampled allowance, which folds in here): each body at its own stated accuracy, no
/// hand-set number. A use recorded within `b` of its edge's curve, which is recorded within
/// `e` of the true intersection (Certified or Sampled alike), bounds its face along a curve
/// within `w = b + e` of the face's true boundary over the use's length `L`: a strip of area
/// `w L`. The volume is the divergence theorem's flux, `1/3` of `(x - c) . n` over the faces
/// about a point `c` in each face's box: an unclosed strip moves it by at most `w L D / 3`,
/// `D` the body's box diagonal. With a Sampled edge's two uses at its deviation `a` this is
/// `BO40a`'s `2 a L` and `2/3 a L D`. Zero for a body of exact trims, which keeps the 1e-9 bar.
fn stated_allowance(body: &Brep) -> Result<(f64, f64), Verdict> {
    let accuracy = scx_mass::RelAccuracy::new(1e-6).unwrap();
    let mut strips = 0.0;
    for f in body.faces() {
        for l in f.loops() {
            for u in l.uses() {
                let e = u.edge();
                let w = u.bound().map_or(0.0, |b| b.acc.reveal_length().mm())
                    + e.accuracy().map_or(0.0, |r| r.acc.reveal_length().mm());
                if w == 0.0 {
                    continue;
                }
                let len =
                    scx_mass::edge_length(e, accuracy, &mut Budget::unlimited(), &Stop::new())
                        .map_err(|e| Verdict::Fail(format!("edge length: {e:?}")))?;
                strips += w * (len.value + len.error);
            }
        }
    }
    let diag = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length());
    Ok((strips * diag / 3.0, strips))
}

fn agree(a: f64, ea: f64, b: f64, eb: f64) -> bool {
    (a - b).abs() <= REL * a.abs().max(b.abs()) + ea + eb
}

fn same(a: &Measure, b: &Measure) -> Result<(), String> {
    if !agree(a.volume, a.volume_err, b.volume, b.volume_err) {
        return Err(format!("volume {} vs {}", a.volume, b.volume));
    }
    if !agree(a.area, a.area_err, b.area, b.area_err) {
        return Err(format!("area {} vs {}", a.area, b.area));
    }
    if (a.regions, a.shells) != (b.regions, b.shells) {
        return Err(format!(
            "regions/shells {:?} vs {:?}",
            (a.regions, a.shells),
            (b.regions, b.shells)
        ));
    }
    Ok(())
}

/// One case's result.
#[derive(Debug)]
enum Verdict {
    Pass,
    Skip(&'static str),
    Fail(String),
}

/// Build `e` and judge it against its own oracle.
fn built(parts: &[Part], e: &E, seed: u64) -> Result<Measure, Verdict> {
    match eval(parts, e) {
        Built::Body(b) => judge(&b, &csg(parts, e), seed).map_err(|v| match v {
            Verdict::Fail(m) => Verdict::Fail(format!("{e:?}: {m}")),
            v => v,
        }),
        Built::Unsupported(n) => Err(Verdict::Skip(n)),
        Built::Failed(m) => Err(Verdict::Fail(format!("{e:?}: {m}"))),
    }
}

/// Two sides, each built and judged on its own thread (XT12a): a side refused after the other
/// is judged still has the other's verdict, and the pair costs the slower side, not both.
/// What comes back is each side's result, as `built` gives it, in the order given.
fn built_pair(
    left: (&[Part], &E, u64),
    right: (&[Part], &E, u64),
) -> (Result<Measure, Verdict>, Result<Measure, Verdict>) {
    std::thread::scope(|s| {
        let r = s.spawn(|| built(right.0, right.1, right.2));
        let l = built(left.0, left.1, left.2);
        (l, r.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
    })
}

/// `l` and `r` are equivalent.
fn equiv(parts: &[Part], l: &E, r: &E, seed: u64) -> Verdict {
    let (ml, mr) = match built_pair((parts, l, seed), (parts, r, mix(&[seed, 1]))) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(Verdict::Fail(m)), _) | (_, Err(Verdict::Fail(m))) => return Verdict::Fail(m),
        (Err(v), _) | (_, Err(v)) => return v,
    };
    match same(&ml, &mr) {
        Ok(()) => Verdict::Pass,
        Err(m) => Verdict::Fail(format!("{l:?} vs {r:?}: {m}")),
    }
}

// ---------------------------------------------------------------------------------------
// The pool

/// The pool: general position (no two faces coplanar or tangent) first, then the pairs
/// that share a plane. `GENERAL` is the count of the first kind.
fn pool() -> (Vec<(&'static str, Part)>, usize) {
    let mut v: Vec<(&'static str, Part)> = vec![
        ("boxA", block([0.0; 3], [10.0; 3])),
        ("boxB", block([5.0, 5.0, 5.0], [10.0; 3])),
        ("boxC", block([3.0, -2.0, 4.0], [8.0, 6.0, 5.0])),
        (
            "cyl",
            Part {
                frame: frame_at([5.0, 5.0, -1.0]),
                shape: Shape::Cylinder {
                    radius: 3.0,
                    height: 12.0,
                },
            },
        ),
        (
            "sphere",
            Part {
                frame: frame_at([11.5, 2.3, 6.2]),
                shape: Shape::Sphere { radius: 4.0 },
            },
        ),
        (
            "turned",
            Part {
                frame: frame_turned([2.0, 2.0, 2.0], [1.0, 1.0, 1.0], 0.5),
                shape: Shape::Block { size: [7.0; 3] },
            },
        ),
        (
            "cone",
            Part {
                frame: frame_at([6.0, 4.0, 1.5]),
                shape: Shape::Cone {
                    radii: [4.0, 1.0],
                    height: 9.0,
                },
            },
        ),
        (
            "torus",
            Part {
                frame: frame_at([5.0, 5.0, 5.0]),
                shape: Shape::Torus {
                    major: 5.0,
                    minor: 1.5,
                },
            },
        ),
    ];
    let general = v.len();
    // Shares A's z = 0 and z = 10 planes.
    v.push(("flush", block([5.0, 5.0, 0.0], [10.0; 3])));
    // Shares A's x = 10 face.
    v.push(("abut", block([10.0, 0.0, 0.0], [5.0, 10.0, 10.0])));
    // A sphere whose centre is on A's x = 10 plane: a great circle in a face, a real contact.
    v.push((
        "sphereOnFace",
        Part {
            frame: frame_at([10.0, 2.0, 6.0]),
            shape: Shape::Sphere { radius: 4.0 },
        },
    ));
    (v, general)
}

/// The parts, twice over: index `k + n` is a second body built the same as `k`.
fn doubled(pool: &[(&'static str, Part)]) -> Vec<Part> {
    pool.iter()
        .chain(pool.iter())
        .map(|(_, part)| part.clone())
        .collect()
}

// ---------------------------------------------------------------------------------------
// The sweep

/// Cases known to fail today: `(cause, law, label)`. The sweeps skip them; each cause has
/// an ignored test (`known_*`) that runs its cases and asserts they pass.
const KNOWN: &[(&str, &str, &str)] = &[
    ("build", "absorption-intersection", "torus/boxB"),
    ("build", "absorption-union", "torus/boxB"),
    ("loops", "absorption-intersection", "cone/boxC"),
    ("loops", "absorption-intersection", "sphereOnFace/sphere"),
    ("loops", "absorption-union", "cone/boxC"),
    ("loops", "absorption-union", "sphere/abut"),
    ("loops", "absorption-union", "sphereOnFace/sphere"),
    ("loops", "associativity-intersection", "turned/cone/torus"),
    ("loops", "associativity-union", "turned/cone/torus"),
    ("loops", "distributivity", "cone/boxA/boxC"),
    ("loops", "distributivity", "cone/boxC/turned"),
    ("loops", "distributivity", "cyl/boxA/turned"),
    ("loops", "distributivity", "cyl/boxB/turned"),
    ("loops", "distributivity", "cyl/boxC/turned"),
    ("loops", "distributivity", "torus/turned/cone"),
    ("loops", "partition", "cone/boxC"),
    ("loops", "partition", "cyl/boxB"),
    ("loops", "partition", "cyl/flush"),
    ("loops", "partition", "sphere/abut"),
    ("loops", "partition", "sphereOnFace/sphere"),
    ("loops", "partition", "torus/flush"),
    ("tracegap", "distributivity", "boxC/cone/torus"),
    ("tracegap", "distributivity", "sphere/cone/torus"),
    ("uvundecided", "absorption-intersection", "boxB/torus"),
    ("uvundecided", "absorption-intersection", "sphere/abut"),
    ("uvundecided", "distributivity", "boxA/boxB/cyl"),
    ("uvundecided", "distributivity", "boxB/boxA/cyl"),
    ("uvundecided", "distributivity", "cyl/boxA/boxB"),
    ("uvundecided", "partition", "torus/boxB"),
];

fn known_cause(c: &Case) -> Option<&'static str> {
    KNOWN
        .iter()
        .find(|&&(_, l, n)| l == c.law && n == c.label)
        .map(|&(cause, ..)| cause)
}

/// Run the known cases of `cause`: every one must pass (fails until `BO10b` fixes it).
fn run_cause(cause: &'static str) {
    let cases: Vec<Case> = ALL_LAWS
        .iter()
        .flat_map(|cases| cases())
        .filter(|c| known_cause(c) == Some(cause))
        .collect();
    sweep_all(cause, &cases, "");
}

struct Case {
    law: &'static str,
    label: String,
    run: Box<dyn Fn() -> Verdict + Send + Sync>,
}

fn case(
    law: &'static str,
    label: String,
    run: impl Fn() -> Verdict + Send + Sync + 'static,
) -> Case {
    Case {
        law,
        label,
        run: Box::new(run),
    }
}

/// Run the cases (known failures excepted) over every core, print the coverage, and assert
/// that none failed.
fn sweep(law: &str, cases: Vec<Case>) {
    let cases: Vec<Case> = cases
        .into_iter()
        .filter(|c| known_cause(c).is_none())
        .collect();
    let (cases, note) = match sample_size() {
        None => (cases, String::new()),
        Some(per) => {
            let total = cases.len();
            let cases = sample_of(cases, per);
            let note = format!(" [SAMPLE {} of {total} cases]", cases.len());
            (cases, note)
        }
    };
    sweep_all(law, &cases, &note);
}

/// The sample size from `SCX_ALGEBRA_SAMPLE` (XT7): unset runs the full sweep; `1` or `2` runs that
/// many cases of every (law, shape family) the law has. Any other value is an error, so a
/// misspelt setting cannot quietly run the full sweep or nothing.
fn sample_size() -> Option<usize> {
    let v = std::env::var("SCX_ALGEBRA_SAMPLE").ok()?;
    match v.trim().parse::<usize>() {
        Ok(n @ 1..=2) => Some(n),
        _ => panic!("SCX_ALGEBRA_SAMPLE must be 1 or 2 (or unset), got {v:?}"),
    }
}

/// The pool pieces by name: `(name, solid kind, rank)`. The kind is what a family is made of
/// (the boxes with flush and abut, their contact variants, are one kind; so are the quadrics
/// cylinder, cone and sphere with sphereOnFace; turned and torus, the NURBS-bound solid, stand
/// alone). The rank is the cost, from a one-off timing of a sample (cone, sphere and torus
/// operands made the slowest cases): the cheapest case of a family is the lowest total rank,
/// after [`MEASURED`].
const PIECES: &[(&str, &str, u32)] = &[
    ("boxA", "box", 0),
    ("boxB", "box", 0),
    ("boxC", "box", 0),
    ("flush", "box", 0),
    ("abut", "box", 0),
    ("turned", "turned", 1),
    ("cyl", "quadric", 1),
    ("sphere", "quadric", 2),
    ("sphereOnFace", "quadric", 2),
    ("cone", "quadric", 3),
    ("torus", "torus", 3),
];

/// Measured cost of the cases whose families the piece ranks order badly (XT12b): `(law,
/// label, seconds)`, the process CPU seconds of the case run alone (test profile, every case of
/// the family timed in one run). A case listed here ranks by these seconds before its piece
/// rank; a case not listed counts 0 s (almost every case costs under 1.1 s), so a family is
/// listed whole or not at all. Each pick keeps its family's verdict kind: the families' cases
/// all pass, or all skip for the same cause.
const MEASURED: &[(&str, &str, u32)] = &[
    // Three quadrics and the torus: cyl/cone/torus over cyl/sphere/torus (both pass).
    ("associativity-union", "cyl/sphere/torus", 108),
    ("associativity-union", "cyl/cone/torus", 59),
    ("associativity-union", "sphere/cone/torus", 108),
    // A box against the torus moved (all skip `ssi_pair` on the far side): boxC, not boxA.
    ("rigid-motion", "union boxA/torus", 36),
    ("rigid-motion", "union boxC/torus", 9),
    ("rigid-motion", "intersection boxA/torus", 64),
    ("rigid-motion", "intersection boxC/torus", 8),
    ("rigid-motion", "difference boxA/torus", 67),
    ("rigid-motion", "difference torus/boxA", 93),
    ("rigid-motion", "difference boxC/torus", 10),
    ("rigid-motion", "difference torus/boxC", 13),
];

fn measured(c: &Case) -> u32 {
    MEASURED
        .iter()
        .find(|&&(l, n, _)| l == c.law && n == c.label)
        .map_or(0, |&(.., s)| s)
}

/// A case's family and its rank: its law, the leading word of its label when the label is
/// `<word> a/b/..` (rigid-motion, determinism), and the set of solid kinds of the operands. A
/// label that is no list of pool names (the collar cases) is its own family. The rank is the
/// measured cost ([`MEASURED`]), then the sum of the pieces' ranks.
fn family(c: &Case) -> ((&'static str, String), (u32, u32)) {
    let (head, names) = c.label.rsplit_once(' ').unwrap_or(("", &c.label));
    let pieces: Option<Vec<&(&str, &str, u32)>> = names
        .split('/')
        .map(|n| PIECES.iter().find(|p| p.0 == n))
        .collect();
    match pieces {
        Some(ps) => {
            let kinds: std::collections::BTreeSet<&str> = ps.iter().map(|p| p.1).collect();
            let key = format!("{head} {}", kinds.into_iter().collect::<Vec<_>>().join("+"));
            ((c.law, key), (measured(c), ps.iter().map(|p| p.2).sum()))
        }
        None => ((c.law, c.label.clone()), (measured(c), 0)),
    }
}

/// The `per` cheapest cases (by rank, then list order) of each family (see [`family`]), in
/// list order.
fn sample_of(cases: Vec<Case>, per: usize) -> Vec<Case> {
    let mut by = BTreeMap::<(&'static str, String), Vec<((u32, u32), usize)>>::new();
    for (k, c) in cases.iter().enumerate() {
        let (key, rank) = family(c);
        by.entry(key).or_default().push((rank, k));
    }
    let mut keep = std::collections::BTreeSet::new();
    for mut v in by.into_values() {
        v.sort_unstable();
        keep.extend(v.into_iter().take(per).map(|(_, k)| k));
    }
    cases
        .into_iter()
        .enumerate()
        .filter(|(k, _)| keep.contains(k))
        .map(|(_, c)| c)
        .collect()
}

/// [`sweep`] over exactly `cases`; `note` is appended to the coverage line.
fn sweep_all(law: &str, cases: &[Case], note: &str) {
    let next = Mutex::new(0usize);
    let out: Mutex<Vec<(usize, Verdict)>> = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism()
        .map_or(2, usize::from)
        .min(8);
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                loop {
                    let k = {
                        let mut n = next.lock().unwrap();
                        let k = *n;
                        *n += 1;
                        k
                    };
                    let Some(c) = cases.get(k) else { break };
                    let v = (c.run)();
                    out.lock().unwrap().push((k, v));
                }
            });
        }
    });
    let mut out = out.into_inner().unwrap();
    out.sort_by_key(|&(k, _)| k);
    let (mut pass, mut skips, mut fails) = (0, BTreeMap::<&str, usize>::new(), Vec::new());
    for (k, v) in out {
        match v {
            Verdict::Pass => pass += 1,
            Verdict::Skip(n) => *skips.entry(n).or_default() += 1,
            Verdict::Fail(m) => fails.push(format!("{} {}: {m}", cases[k].law, cases[k].label)),
        }
    }
    println!(
        "coverage {law}: {pass} asserted, {} unsupported {skips:?}, {} failed{note}",
        skips.values().sum::<usize>(),
        fails.len()
    );
    assert!(
        fails.is_empty(),
        "{} failed:\n{}",
        fails.len(),
        fails.join("\n")
    );
}

/// [`sweep`] over shard `part` of `parts`: every `parts`-th case from `part` (known failures
/// excepted), so the shards of a law together run its whole list once, each case in one shard.
fn sweep_part(law: &str, cases: Vec<Case>, part: usize, parts: usize) {
    let (cases, note) = if let Some(per) = sample_size() {
        // The sample is chosen from the whole law, then dealt out to the shards in turn.
        let all: Vec<Case> = cases
            .into_iter()
            .filter(|c| known_cause(c).is_none())
            .collect();
        let total = all.len();
        let sample = sample_of(all, per);
        let note = format!(" [SAMPLE {} of the law's {total} cases]", sample.len());
        let mine = sample
            .into_iter()
            .enumerate()
            .filter(|&(k, _)| k % parts == part)
            .map(|(_, c)| c)
            .collect::<Vec<_>>();
        (mine, note)
    } else {
        let mine = cases
            .into_iter()
            .enumerate()
            .filter(|&(k, ref c)| k % parts == part && known_cause(c).is_none())
            .map(|(_, c)| c)
            .collect::<Vec<_>>();
        (mine, String::new())
    };
    sweep_all(&format!("{law} {part}/{parts}"), &cases, &note);
}

/// A law too long for one test (XT6): a module of tests `part_0` .. that each sweep every
/// `parts`-th case, so the runner spreads the law over its pool. The parts must be listed
/// `0 ..` in order; the module's `PARTS` is their count.
macro_rules! shards {
    ($name:ident, $law:literal, $cases:ident, [$($k:literal => $part:ident),+ $(,)?]) => {
        mod $name {
            use super::{$cases, sweep_part};
            const PARTS: usize = [$($k),+].len();
            const _: () = {
                let ks = [$($k),+];
                let mut i = 0;
                while i < PARTS {
                    assert!(ks[i] == i, "parts must be listed 0, 1, .. in order");
                    i += 1;
                }
            };
            $(
                #[test]
                fn $part() {
                    sweep_part($law, $cases(), $k, PARTS);
                }
            )+
        }
    };
}

fn pairs(n: usize) -> Vec<(usize, usize)> {
    (0..n)
        .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
        .collect()
}

fn ordered(n: usize) -> Vec<(usize, usize)> {
    (0..n)
        .flat_map(|a| (0..n).filter(move |&b| a != b).map(move |b| (a, b)))
        .collect()
}

fn triples(n: usize) -> Vec<(usize, usize, usize)> {
    pairs(n)
        .into_iter()
        .flat_map(|(a, b)| (b + 1..n).map(move |c| (a, b, c)))
        .collect()
}

fn seed_of(label: &str) -> u64 {
    mix(&[
        label.len() as u64,
        label.bytes().map(u64::from).sum::<u64>(),
        0xb010,
    ])
}

/// A law over the ordered or unordered pairs of the whole pool.
fn pair_law(
    law: &'static str,
    ordered_pairs: bool,
    mk: impl Fn(usize, usize) -> (E, E) + Copy + Send + Sync + 'static,
) -> Vec<Case> {
    let (pool, _) = pool();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let parts = std::sync::Arc::new(doubled(&pool));
    let list = if ordered_pairs {
        ordered(pool.len())
    } else {
        pairs(pool.len())
    };
    list.into_iter()
        .map(|(a, b)| {
            let parts = parts.clone();
            let label = format!("{}/{}", names[a], names[b]);
            let seed = seed_of(&label);
            case(law, label, move || {
                let (l, r) = mk(a, b);
                equiv(&parts, &l, &r, seed)
            })
        })
        .collect()
}

fn triple_law(
    law: &'static str,
    mk: impl Fn(usize, usize, usize) -> (E, E) + Copy + Send + Sync + 'static,
    permute: bool,
) -> Vec<Case> {
    let (pool, general) = pool();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let parts = std::sync::Arc::new(doubled(&pool));
    let mut out = Vec::new();
    for (a, b, c) in triples(general) {
        let rolls: &[(usize, usize, usize)] = if permute {
            &[(a, b, c), (b, a, c), (c, a, b)]
        } else {
            &[(a, b, c)]
        };
        for &(x, y, z) in rolls {
            let parts = parts.clone();
            let label = format!("{}/{}/{}", names[x], names[y], names[z]);
            let seed = seed_of(&label);
            out.push(case(law, label, move || {
                let (l, r) = mk(x, y, z);
                equiv(&parts, &l, &r, seed)
            }));
        }
    }
    out
}

// ---------------------------------------------------------------------------------------
// The laws

fn cases_commutativity_of_union() -> Vec<Case> {
    pair_law("commutativity-union", false, |a, b| {
        (u(p(a), p(b)), u(p(b), p(a)))
    })
}

shards!(
    commutativity_of_union,
    "commutativity-union",
    cases_commutativity_of_union,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
    ]
);

fn cases_commutativity_of_intersection() -> Vec<Case> {
    pair_law("commutativity-intersection", false, |a, b| {
        (i(p(a), p(b)), i(p(b), p(a)))
    })
}

shards!(
    commutativity_of_intersection,
    "commutativity-intersection",
    cases_commutativity_of_intersection,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
        4 => part_4,
    ]
);

fn cases_idempotence_of_union_and_intersection() -> Vec<Case> {
    let (pool, _) = pool();
    let n = pool.len();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let parts = std::sync::Arc::new(doubled(&pool));
    let mut cases = Vec::new();
    for (k, name) in names.iter().enumerate() {
        for (law, which) in [
            ("idempotence-union", true),
            ("idempotence-intersection", false),
        ] {
            let parts = parts.clone();
            let label = (*name).to_string();
            let seed = seed_of(&label);
            cases.push(case(law, label, move || {
                let l = if which {
                    u(p(k), p(k + n))
                } else {
                    i(p(k), p(k + n))
                };
                equiv(&parts, &l, &p(k), seed)
            }));
        }
    }
    cases
}

#[test]
fn idempotence_of_union_and_intersection() {
    sweep("idempotence", cases_idempotence_of_union_and_intersection());
}

fn cases_self_difference_is_empty() -> Vec<Case> {
    let (pool, _) = pool();
    let n = pool.len();
    let parts = std::sync::Arc::new(doubled(&pool));
    (0..n)
        .map(|k| {
            let parts = parts.clone();
            let label = pool[k].0.to_string();
            case("self-difference", label, move || {
                match eval(&parts, &d(p(k), p(k + n))) {
                    Built::Body(b) => {
                        let solid = b.regions().filter(|r| r.is_solid()).count();
                        if solid == 0 && b.faces().len() == 0 {
                            Verdict::Pass
                        } else {
                            Verdict::Fail(format!(
                                "{solid} solid regions, {} faces",
                                b.faces().len()
                            ))
                        }
                    }
                    Built::Unsupported(n) => Verdict::Skip(n),
                    Built::Failed(m) => Verdict::Fail(m),
                }
            })
        })
        .collect()
}

#[test]
fn self_difference_is_empty() {
    sweep("self-difference", cases_self_difference_is_empty());
}

fn cases_absorption() -> Vec<Case> {
    let mut cases = pair_law("absorption-union", true, |a, b| {
        (u(p(a), i(p(a), p(b))), p(a))
    });
    cases.extend(pair_law("absorption-intersection", true, |a, b| {
        (i(p(a), u(p(a), p(b))), p(a))
    }));
    cases
}

#[test]
fn absorption() {
    sweep("absorption", cases_absorption());
}

fn cases_partition_as_a_union() -> Vec<Case> {
    pair_law("partition", true, |a, b| {
        (u(d(p(a), p(b)), i(p(a), p(b))), p(a))
    })
}

#[test]
fn partition_as_a_union() {
    sweep("partition", cases_partition_as_a_union());
}

/// A volume relation: `parts of e` sum to `want` over the bodies of `terms`.
fn volume_of(parts: &[Part], e: &E, seed: u64) -> Result<Measure, Verdict> {
    built(parts, e, seed)
}

fn cases_partition_and_inclusion_exclusion_in_volume() -> Vec<Case> {
    let (pool, _) = pool();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let parts = std::sync::Arc::new(doubled(&pool));
    let mut cases = Vec::new();
    for (a, b) in ordered(pool.len()) {
        let parts = parts.clone();
        let label = format!("{}/{}", names[a], names[b]);
        let seed = seed_of(&label);
        cases.push(case("volume-relations", label, move || {
            // vol(A - B) + vol(A and B) = vol(A); vol(A or B) = vol(A) + vol(B) - vol(A and B).
            // The five bodies are built and judged side by side (XT12b); the verdict is the first
            // error in this order, as when they ran in turn.
            let es = [p(a), p(b), d(p(a), p(b)), i(p(a), p(b)), u(p(a), p(b))];
            let rs: Vec<Result<Measure, Verdict>> = std::thread::scope(|s| {
                let hs: Vec<_> = es
                    .iter()
                    .map(|e| s.spawn(|| volume_of(&parts, e, seed)))
                    .collect();
                hs.into_iter()
                    .map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
                    .collect()
            });
            let ms: Vec<Measure> = match rs.into_iter().collect::<Result<_, _>>() {
                Ok(v) => v,
                Err(v) => return v,
            };
            let [va, vb, vd, vi, vu] = [0, 1, 2, 3, 4].map(|k| &ms[k]);
            let err = vd.volume_err + vi.volume_err + va.volume_err;
            if (vd.volume + vi.volume - va.volume).abs() > REL * va.volume + err {
                return Verdict::Fail(format!(
                    "partition: {} + {} != {}",
                    vd.volume, vi.volume, va.volume
                ));
            }
            let err = vu.volume_err + va.volume_err + vb.volume_err + vi.volume_err;
            let want = va.volume + vb.volume - vi.volume;
            if (vu.volume - want).abs() > REL * want + err {
                return Verdict::Fail(format!("inclusion-exclusion: {} != {want}", vu.volume));
            }
            Verdict::Pass
        }));
    }
    cases
}

shards!(
    partition_and_inclusion_exclusion_in_volume,
    "volume-relations",
    cases_partition_and_inclusion_exclusion_in_volume,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
        4 => part_4,
        5 => part_5,
        6 => part_6,
        7 => part_7,
        8 => part_8,
        9 => part_9,
        10 => part_10,
        11 => part_11,
    ]
);

/// A box about every pool member: a body to take complements in.
fn with_box(mut parts: Vec<Part>) -> (Vec<Part>, usize) {
    parts.push(block([-5.0; 3], [30.0; 3]));
    let x = parts.len() - 1;
    (parts, x)
}

fn cases_de_morgan_in_a_box() -> Vec<Case> {
    let (pool, _) = pool();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let (parts, x) = with_box(doubled(&pool));
    let parts = std::sync::Arc::new(parts);
    let mut cases = Vec::new();
    for (a, b) in pairs(pool.len()) {
        let parts = parts.clone();
        let label = format!("{}/{}", names[a], names[b]);
        let seed = seed_of(&label);
        cases.push(case("de-morgan", label, move || {
            // The two laws are judged side by side (XT12b); the first's verdict stands unless
            // it passes, as when they ran in turn.
            let (v, w) = std::thread::scope(|s| {
                let w = s.spawn(|| {
                    equiv(
                        &parts,
                        &d(p(x), i(p(a), p(b))),
                        &u(d(p(x), p(a)), d(p(x), p(b))),
                        mix(&[seed, 2]),
                    )
                });
                let v = equiv(
                    &parts,
                    &d(p(x), u(p(a), p(b))),
                    &i(d(p(x), p(a)), d(p(x), p(b))),
                    seed,
                );
                (v, w.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
            });
            if !matches!(v, Verdict::Pass) {
                return v;
            }
            w
        }));
    }
    cases
}

shards!(
    de_morgan_in_a_box,
    "de-morgan",
    cases_de_morgan_in_a_box,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
        4 => part_4,
    ]
);

fn cases_associativity_of_union() -> Vec<Case> {
    triple_law(
        "associativity-union",
        |a, b, c| (u(u(p(a), p(b)), p(c)), u(p(a), u(p(b), p(c)))),
        false,
    )
}

shards!(
    associativity_of_union,
    "associativity-union",
    cases_associativity_of_union,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
    ]
);

fn cases_associativity_of_intersection() -> Vec<Case> {
    triple_law(
        "associativity-intersection",
        |a, b, c| (i(i(p(a), p(b)), p(c)), i(p(a), i(p(b), p(c)))),
        false,
    )
}

shards!(
    associativity_of_intersection,
    "associativity-intersection",
    cases_associativity_of_intersection,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
        4 => part_4,
        5 => part_5,
        6 => part_6,
        7 => part_7,
        8 => part_8,
    ]
);

fn cases_distributivity_of_intersection_over_union() -> Vec<Case> {
    triple_law(
        "distributivity",
        |a, b, c| (i(p(a), u(p(b), p(c))), u(i(p(a), p(b)), i(p(a), p(c)))),
        true,
    )
}

shards!(
    distributivity_of_intersection_over_union,
    "distributivity",
    cases_distributivity_of_intersection_over_union,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
        4 => part_4,
        5 => part_5,
    ]
);

// ---------------------------------------------------------------------------------------
// Coaxial collars (the radial order at a shared circular edge, R2; solidcraft#20408)

/// Two collars of radius `r` on the x axis, each on a block: `A` has its block over
/// `x in [-6, 0]` and its collar over `[0, a1]`; `B` has its collar over `[b0, 8]` and its
/// block over `[8, 14]`. The collars overlap over `a1 - b0` (`0` when they meet in a ring).
/// With `blocks` false the operands are the bare collars. Parts: 0 and 1 the blocks, 2 and 3
/// the collars of A and B.
struct Collars {
    parts: Vec<Part>,
    a: E,
    b: E,
    /// The overlap length.
    ell: f64,
    r: f64,
}

fn collars(a1: f64, b0: f64, blocks: bool) -> Collars {
    let r = 1.3;
    let parts = vec![
        block([-6.0, -3.0, -3.0], [6.0, 6.0, 6.0]),
        block([8.0, -3.0, -3.0], [6.0, 6.0, 6.0]),
        collar(0.0, a1, r),
        collar(b0, 8.0, r),
    ];
    let (a, b) = if blocks {
        (u(p(0), p(2)), u(p(1), p(3)))
    } else {
        (p(2), p(3))
    };
    Collars {
        parts,
        a,
        b,
        ell: a1 - b0,
        r,
    }
}

fn collar_cases() -> Vec<(&'static str, Collars)> {
    vec![
        ("bare overlap 2", collars(5.0, 3.0, false)),
        ("bare ring", collars(4.0, 4.0, false)),
        ("blocks overlap 2", collars(5.0, 3.0, true)),
        ("blocks ring", collars(4.0, 4.0, true)),
    ]
}

/// One collar case: both orders of union, intersection and the differences, each judged
/// against the oracle, with `vol(A or B) = vol(A) + vol(B) - pi r^2 l`.
fn collar_case(c: &Collars, seed: u64) -> Verdict {
    let (a, b) = (c.a.clone(), c.b.clone());
    let v = equiv(
        &c.parts,
        &u(a.clone(), b.clone()),
        &u(b.clone(), a.clone()),
        seed,
    );
    if !matches!(v, Verdict::Pass) {
        return v;
    }
    let v = equiv(
        &c.parts,
        &i(a.clone(), b.clone()),
        &i(b.clone(), a.clone()),
        mix(&[seed, 1]),
    );
    if !matches!(v, Verdict::Pass) {
        return v;
    }
    let tube = PI * c.r * c.r * c.ell;
    // The operands' own volumes by measure, and the union's by the closed form.
    let m = |e: &E, s: u64| built(&c.parts, e, s);
    let (ma, mb, mu, mi) = match (
        m(&a, mix(&[seed, 2])),
        m(&b, mix(&[seed, 3])),
        m(&u(a.clone(), b.clone()), mix(&[seed, 4])),
        m(&i(a.clone(), b.clone()), mix(&[seed, 5])),
    ) {
        (Ok(x), Ok(y), Ok(z), Ok(w)) => (x, y, z, w),
        (Err(v), ..) | (_, Err(v), ..) | (_, _, Err(v), _) | (.., Err(v)) => return v,
    };
    let want = ma.volume + mb.volume - tube;
    let err = ma.volume_err + mb.volume_err + mu.volume_err;
    if (mu.volume - want).abs() > REL * want + err {
        return Verdict::Fail(format!(
            "union volume {} != {want} (overlap {tube})",
            mu.volume
        ));
    }
    if (mi.volume - tube).abs() > REL * tube.max(1.0) + mi.volume_err {
        return Verdict::Fail(format!("intersection volume {} != {tube}", mi.volume));
    }
    for (x, y, vx) in [(&a, &b, ma.volume), (&b, &a, mb.volume)] {
        let Ok(md) = m(&d(x.clone(), y.clone()), mix(&[seed, 6])) else {
            return Verdict::Fail("difference not built".into());
        };
        if (md.volume - (vx - tube)).abs() > REL * vx + md.volume_err + 1e-9 {
            return Verdict::Fail(format!("difference volume {} != {}", md.volume, vx - tube));
        }
    }
    // The union is one solid region of one shell.
    if (mu.regions, mu.shells) != (1, 1) {
        return Verdict::Fail(format!(
            "union regions/shells {:?}",
            (mu.regions, mu.shells)
        ));
    }
    Verdict::Pass
}

fn cases_collars_in_both_operand_orders() -> Vec<Case> {
    collar_cases()
        .into_iter()
        .map(|(name, c)| {
            let seed = seed_of(name);
            case("collars", name.to_string(), move || collar_case(&c, seed))
        })
        .collect()
}

#[test]
fn collars_in_both_operand_orders() {
    sweep("collars", cases_collars_in_both_operand_orders());
}

/// solidcraft#20408 as its geometry: a hoop and a back, each a swept part ending in a collar
/// of radius 1.3 mm, the two collars coaxial and overlapping over exactly 2 mm; the union
/// is one solid of the operands' volumes less `pi 1.3^2 2`. (The pin's two records are
/// DT4's, once they can be read.)
fn cases_issue_20408_collars_union() -> Vec<Case> {
    collar_cases()
        .into_iter()
        .filter(|(n, _)| n.contains("blocks overlap"))
        .map(|(name, c)| {
            let seed = seed_of(name);
            case("issue-20408", name.to_string(), move || {
                collar_case(&c, seed)
            })
        })
        .collect()
}

#[test]
fn issue_20408_collars_union() {
    sweep("issue-20408", cases_issue_20408_collars_union());
}

// ---------------------------------------------------------------------------------------
// Rigid motion and determinism

/// The rotation by `angle` about `axis` of `v`, and the part moved by it and `t`.
fn moved(part: &Part, t: [f64; 3]) -> Part {
    let axis = [1.0, 2.0, 3.0];
    let n = (14.0_f64).sqrt();
    let k = axis.map(|v| v / n);
    let (s, c) = scx_num::fmath::sin_cos(0.7);
    let rot = |v: [f64; 3]| -> [f64; 3] {
        let kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
        let kxv = [
            k[1] * v[2] - k[2] * v[1],
            k[2] * v[0] - k[0] * v[2],
            k[0] * v[1] - k[1] * v[0],
        ];
        [0, 1, 2].map(|j| v[j] * c + kxv[j] * s + k[j] * kv * (1.0 - c))
    };
    let o = rot(part.frame.origin);
    Part {
        frame: TFrame {
            origin: [o[0] + t[0], o[1] + t[1], o[2] + t[2]],
            x: rot(part.frame.x),
            y: rot(part.frame.y),
            z: rot(part.frame.z),
        },
        shape: part.shape.clone(),
    }
}

fn cases_rigid_motion() -> Vec<Case> {
    let (pool, general) = pool();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let plain = std::sync::Arc::new(doubled(&pool));
    let t = [1.0e6, -1.0e6, 1.0e6];
    let far = std::sync::Arc::new(plain.iter().map(|q| moved(q, t)).collect::<Vec<_>>());
    let mut cases = Vec::new();
    for (a, b) in ordered(general) {
        for (law, which) in [("union", 0), ("intersection", 1), ("difference", 2)] {
            if which < 2 && a > b {
                continue;
            }
            let (plain, far) = (plain.clone(), far.clone());
            let label = format!("{law} {}/{}", names[a], names[b]);
            let seed = seed_of(&label);
            cases.push(case("rigid-motion", label, move || {
                let e = match which {
                    0 => u(p(a), p(b)),
                    1 => i(p(a), p(b)),
                    _ => d(p(a), p(b)),
                };
                let (m0, m1) = match built_pair((&plain, &e, seed), (&far, &e, seed)) {
                    (Ok(x), Ok(y)) => (x, y),
                    (Err(Verdict::Fail(m)), _) | (_, Err(Verdict::Fail(m))) => {
                        return Verdict::Fail(m);
                    }
                    (Err(v), _) | (_, Err(v)) => return v,
                };
                match same(&m0, &m1) {
                    Ok(()) => Verdict::Pass,
                    Err(m) => Verdict::Fail(format!("moved: {m}")),
                }
            }));
        }
    }
    cases
}

shards!(
    rigid_motion,
    "rigid-motion",
    cases_rigid_motion,
    [
        0 => part_0,
        1 => part_1,
        2 => part_2,
        3 => part_3,
        4 => part_4,
    ]
);

fn cases_determinism_of_encodings() -> Vec<Case> {
    let (pool, _) = pool();
    let names: Vec<&str> = pool.iter().map(|&(n, _)| n).collect();
    let parts = std::sync::Arc::new(doubled(&pool));
    let mut cases = Vec::new();
    for (a, b) in pairs(pool.len()) {
        for (law, which) in [("union", 0), ("intersection", 1), ("difference", 2)] {
            let parts = parts.clone();
            let label = format!("{law} {}/{}", names[a], names[b]);
            cases.push(case("determinism", label, move || {
                let e = match which {
                    0 => u(p(a), p(b)),
                    1 => i(p(a), p(b)),
                    _ => d(p(a), p(b)),
                };
                let enc = |e: &E| match eval(&parts, e) {
                    Built::Body(b) => Ok(scx_record::encode(&b).map_err(|e| format!("{e:?}"))),
                    Built::Unsupported(n) => Err(Verdict::Skip(n)),
                    Built::Failed(m) => Err(Verdict::Fail(m)),
                };
                match (enc(&e), enc(&e)) {
                    (Ok(x), Ok(y)) => match (x, y) {
                        (Ok(x), Ok(y)) if x == y => Verdict::Pass,
                        (Ok(_), Ok(_)) => Verdict::Fail("encodings differ between two runs".into()),
                        (Err(m), _) | (_, Err(m)) => Verdict::Fail(m),
                    },
                    (Err(v), _) | (_, Err(v)) => v,
                }
            }));
        }
    }
    cases
}

shards!(
    determinism_of_encodings,
    "determinism",
    cases_determinism_of_encodings,
    [
        0 => part_0,
        1 => part_1,
    ]
);

// ---------------------------------------------------------------------------------------
// Known failures, for BO10b

/// Every law's test, to collect their cases.
const ALL_LAWS: &[fn() -> Vec<Case>] = &[
    cases_commutativity_of_union,
    cases_commutativity_of_intersection,
    cases_idempotence_of_union_and_intersection,
    cases_self_difference_is_empty,
    cases_absorption,
    cases_partition_as_a_union,
    cases_partition_and_inclusion_exclusion_in_volume,
    cases_de_morgan_in_a_box,
    cases_associativity_of_union,
    cases_associativity_of_intersection,
    cases_distributivity_of_intersection_over_union,
    cases_collars_in_both_operand_orders,
    cases_issue_20408_collars_union,
    cases_rigid_motion,
    cases_determinism_of_encodings,
];

#[test]
#[ignore = "BO10b: Defect(Build) on a torus against a box's union or intersection with it (absorption)"]
fn known_build() {
    run_cause("build");
}

#[test]
#[ignore = "BO10b: Defect(Loops) when an operand is an earlier Boolean result (X op (X op Y)) with a cylinder, cone or sphere"]
fn known_loops() {
    run_cause("loops");
}

#[test]
fn known_tracegap() {
    run_cause("tracegap");
}

#[test]
#[ignore = "BO10b: Defect(UvUndecided) on a box meeting a cylinder, sphere or torus"]
fn known_uvundecided() {
    run_cause("uvundecided");
}
