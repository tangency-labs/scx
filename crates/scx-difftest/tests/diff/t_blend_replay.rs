// Written for solidcorex. Apache-2.0.
//! The pin's own blend tests (research 81 §58, row `PR3`) replayed through `scx_blend::blend_with`:
//! the files `solidcore-ops/tests/blend.rs`, `tangent_rollover.rs`, and `solidcore/tests/`
//! `wr697_ball_corner.rs`, `blend_bead_section.rs` and the like, beyond what `t_fillets` runs.
//!
//! **What a case is.** One pin test (or one row of a loop in a test), named
//! `<file>::<test>[#<row>]`. Its input is built in scx with the constructors scx has
//! (`scx_make` and `scx_boolean`), its edges and vertices are found by position as the pin's
//! `edge_at` does, the blend is asked, and the result is judged against the test's closed form
//! (a volume or a section area times a length): the closed form is the truth, never the pin's
//! number. Each case writes one line of `blend_replay_count.txt`:
//!
//! - `built truth`: built, the contract holds, the volume meets the closed form;
//! - `built sampled owed=<Kind>`: the same, by a ported method scx has not certified
//!   (`Basis::Sampled`, 04 §1 12-01), ranked below `built truth`; off the closed form it lands
//!   `differs` like any build;
//! - `refused <name>`: refused by a stable error name (a pass where the pin's test asks for a
//!   refusal); a blend's refusal ends ` pin=refused` where the test asks for it, ` pin=built`
//!   where the test builds (for the parity table);
//! - `unsupported <what>`: an input constructor or an option scx does not have, or a blend scx
//!   names unsupported (a blend's, ending ` pin=...` as a refusal does);
//! - `differs <what> <relative error>`: built, but off the closed form (or the contract).
//!
//! **The gate.** The test fails when a case's line differs from the file's: it lands lower
//! than the file records (built, refused, unsupported, differs, in that order), or higher, or
//! at the same rank by another name (a rise is re-blessed, so the file is never stale and a
//! later fall back to the old rank is caught); and when a recorded case is missing, or a
//! built case fails its truth. `SCX_BLESS_BLEND_REPLAY=1` rewrites the file. `SCX_BLEND_REPLAY_ONLY=text`
//! runs the cases whose ids hold `text`.
//!
//! This is the first slice of the pin's blend tests: the rest are listed in research 81 §60.

// The closed-form oracles use the standard trigonometry: they are the test's own arithmetic,
// not scx geometry.
#![allow(clippy::disallowed_methods)]

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, EdgeOverflow, InsertError, SetBack, Size,
    edge_faces_along,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

use super::proofs::{Counts, counts};
use super::{boundaries, sampled};

const BLESS: &str = "SCX_BLESS_BLEND_REPLAY";
const COUNTS: Counts = counts!("blend_replay");
/// The work one scx blend may spend: deterministic and far above what a built case spends.
const BUDGET: u64 = 1_000_000_000;
/// The relative accuracy the volumes are asked for.
const ACCURACY: f64 = 1e-10;

// ---------------------------------------------------------------------------------------
// Outcomes

#[derive(Clone, Debug, PartialEq)]
enum Out {
    BuiltTruth,
    /// Built by a ported method scx has not certified (`Basis::Sampled`, 04 §1 12-01), and
    /// meeting the closed form.
    BuiltSampled(Owed),
    Refused(String),
    Unsupported(String),
    Differs(String),
}

impl Out {
    fn rank(&self) -> u8 {
        match self {
            Self::BuiltTruth => 4,
            Self::BuiltSampled(_) => 3,
            Self::Refused(_) => 2,
            Self::Unsupported(_) => 1,
            Self::Differs(_) => 0,
        }
    }

    fn line(&self) -> String {
        match self {
            Self::BuiltTruth => "built truth -".to_owned(),
            Self::BuiltSampled(o) => format!("built {}", sampled::words(*o)),
            Self::Refused(w) => format!("refused {w}"),
            Self::Unsupported(w) => format!("unsupported {w}"),
            Self::Differs(w) => format!("differs {w}"),
        }
    }
}

/// What a case builds and what the pin's test expects of it.
enum Want {
    /// A volume and its relative tolerance.
    Volume(f64, f64),
    /// The test expects a refusal.
    Refusal,
}

/// A case: its id and how it runs.
struct Case {
    id: String,
    run: Box<dyn Fn() -> Out + Send + Sync>,
}

// ---------------------------------------------------------------------------------------
// Building

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The box from `lo` of size `d`.
fn bx(lo: [f64; 3], d: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(lo[0], lo[1], lo[2]),
        [mm(d[0]), mm(d[1]), mm(d[2])],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &frame(base[0], base[1], base[2]),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The prism of a polygon in the plane `z = z0`, `h` tall.
fn prism(pts: &[(f64, f64)], z0: f64, h: f64) -> Brep {
    let doc = Document::default();
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % pts.len()])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &frame(0.0, 0.0, z0),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

/// The distance from `p` to the edge's curve.
pub(crate) fn edge_distance(body: &Brep, e: EdgeId, p: Point3) -> f64 {
    let Some(edge) = body.edge(e) else {
        return f64::INFINITY;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return f64::INFINITY;
    };
    let (a, b) = (interval.min(), interval.max());
    let d = |t: f64| (curve.point(t) - p).length();
    let n = 256;
    let mut best = (f64::INFINITY, 0);
    for k in 0..=n {
        let v = d(a + (b - a) * f64::from(k) / f64::from(n));
        if v < best.0 {
            best = (v, k);
        }
    }
    let w = (b - a) / f64::from(n);
    let (mut lo, mut hi) = (
        (a + w * f64::from(best.1 - 1)).max(a),
        (a + w * f64::from(best.1 + 1)).min(b),
    );
    for _ in 0..100 {
        let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(m1) < d(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    d((lo + hi) / 2.0)
}

/// The edge through `p`, as the pin's `edge_at`: the nearest edge that passes within its own
/// stated accuracy of `p` (its recorded one, or the body's resolution where none is recorded).
/// A proved curve may stand off the exact point it stands for by that much.
fn edge_at(body: &Brep, p: [f64; 3]) -> Result<EdgeId, Out> {
    let q = Point3::new(p[0], p[1], p[2]);
    let zone = body.resolution().zone().mm();
    body.edges()
        .filter_map(|e| {
            let d = edge_distance(body, e.id(), q);
            let acc = e.accuracy().map_or(zone, |r| r.acc.length().mm());
            (d <= acc).then_some((d, e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, e)| e)
        .ok_or_else(|| Out::Unsupported(format!("no edge at {p:?}")))
}

/// The edge nearest `p` within 0.5, as the pin tests pick (`pick` in its blend regressions):
/// for points copied from a golden run, which lie a little off the edge they mean (the r2 chain
/// of ladder 021: 0.1 and 1e-3 away).
fn edge_near(body: &Brep, p: [f64; 3]) -> Result<EdgeId, Out> {
    let q = Point3::new(p[0], p[1], p[2]);
    body.edges()
        .map(|e| (edge_distance(body, e.id(), q), e.id()))
        .filter(|(d, _)| *d < 0.5)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, e)| e)
        .ok_or_else(|| Out::Unsupported(format!("no edge near {p:?}")))
}

fn vertex_at(body: &Brep, p: [f64; 3]) -> Result<VertexId, Out> {
    let q = Point3::new(p[0], p[1], p[2]);
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .map(|v| v.id())
        .ok_or_else(|| Out::Unsupported(format!("no vertex at {p:?}")))
}

fn edges_at(body: &Brep, ps: &[[f64; 3]]) -> Result<Vec<EdgeId>, Out> {
    ps.iter().map(|p| edge_at(body, *p)).collect()
}

// ---------------------------------------------------------------------------------------
// Asking

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn chord(edges: &[EdgeId], w: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::ChordWidth(mm(w)),
        section: Section::Circle,
    }
}

fn curvature(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    }
}

/// A chamfer of two distances (or a distance and an angle) whose first leg runs along the face
/// `edge_faces_along` takes for `dir`.
fn chamfer_facing(
    body: &Brep,
    e: EdgeId,
    d: f64,
    second: Second,
    dir: [f64; 3],
) -> Result<BlendAsk, Out> {
    let pair = edge_faces_along(
        body,
        e,
        Vec3::new(dir[0], dir[1], dir[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|w| Out::Refused(format!("edge_faces_along {}", w.name())))?;
    let along = if pair[0].1 >= pair[1].1 {
        pair[0].0
    } else {
        pair[1].0
    };
    let chamfer = match second {
        Second::Distance(s) => Chamfer::Distances {
            first: mm(d),
            second: mm(s),
            along,
        },
        Second::Angle(a) => Chamfer::DistanceAngle {
            distance: mm(d),
            angle: a,
            along,
        },
    };
    Ok(BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(chamfer),
        section: Section::Chord,
    })
}

#[derive(Clone, Copy)]
enum Second {
    Distance(f64),
    Angle(f64),
}

fn set_back(body: &Brep, edges: &[EdgeId], v: VertexId, d: f64) -> Vec<SetBack> {
    edges
        .iter()
        .filter(|e| body.edge(**e).is_some_and(|x| x.ends().contains(&v)))
        .map(|e| SetBack {
            edge: *e,
            vertex: Some(v),
            distance: mm(d),
        })
        .collect()
}

/// A radius law from the end nearest `from`, as `fillet_variable` takes it: the pin's
/// variable round is the envelope of the balls ([`LawRound::RollingBall`]).
fn law(radii: &[f64], from: VertexId) -> Result<Size, Out> {
    let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
    EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &values, from)
        .map(Size::law)
        .map_err(|w| Out::Refused(format!("law {w}")))
}

// ---------------------------------------------------------------------------------------
// Running

fn landed(e: &InsertError) -> Out {
    // a two-end-face pass's refusal (row BL14h) lands as its own cause
    if let InsertError::EndFaces { cause, .. } = e {
        return landed(cause);
    }
    let detail = match e {
        InsertError::Corner { kind, .. } => format!(" {kind:?}"),
        InsertError::Unrolled { why, .. } => format!(
            " {}",
            format!("{why:?}")
                .split([' ', '{', '('])
                .next()
                .unwrap_or("")
        ),
        _ => String::new(),
    };
    let named = match e.row() {
        Some(r) => format!("{r}: {}{detail}", e.name()),
        None => format!("{}{detail}", e.name()),
    };
    let named = named.replace(' ', "_");
    match e {
        InsertError::ViaSetback { why, .. } => Out::Unsupported(format!("setback_{why:?}")),
        _ => match e.kind() {
            ErrorKind::Unsupported => Out::Unsupported(named),
            ErrorKind::Refused => Out::Refused(named),
            _ => Out::Differs(format!("failed {named}")),
        },
    }
}

fn scx_volume(b: &Brep) -> Result<f64, String> {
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

/// The blend of `body`, judged against `want`. A refusal or an unsupported blend carries what
/// the pin's test expects (` pin=refused` where it asks for the refusal, else ` pin=built`), so
/// the parity table tells a refusal both share from one where the pin builds.
fn blend(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions, want: &Want) -> Out {
    let landed = match blend_body(body, asks, opts) {
        Ok(b) => return judge(&b, want),
        Err(Err(o)) => o,
        Err(Ok(e)) => landed(&e),
    };
    let pin = match want {
        Want::Refusal => "refused",
        Want::Volume(..) => "built",
    };
    match landed {
        Out::Refused(w) => Out::Refused(format!("{w} pin={pin}")),
        Out::Unsupported(w) => Out::Unsupported(format!("{w} pin={pin}")),
        o => o,
    }
}

/// The blended body, or why not (`Err(Ok(_))`: the blend's own error; `Err(Err(_))`: scx's
/// harness).
fn blend_body(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Result<Brep, Result<InsertError, Out>> {
    let doc = Document::default();
    let settings = crate::proofs::settings(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, opts, &mut cx)
        .map(|b| b.done.body)
        .map_err(Ok)
}

/// A built body against the case's truth and the contract.
fn judge(b: &Brep, want: &Want) -> Out {
    boundaries::look(b);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if let Err(e) = scx_check::contract(b, &mut cx, scx_check::Contacts::Refused) {
        return Out::Differs(format!("contract {e:?}").replace(' ', "_"));
    }
    match want {
        Want::Refusal => Out::Differs("built_where_the_pin_refuses".to_owned()),
        Want::Volume(v, tol) => match scx_volume(b) {
            Ok(got) => {
                let rel = (got - v).abs() / v.abs().max(1.0);
                if rel <= *tol {
                    sampled::owed(b).map_or(Out::BuiltTruth, Out::BuiltSampled)
                } else {
                    Out::Differs(format!("volume {rel:.1e}"))
                }
            }
            Err(e) => Out::Differs(format!("volume? {e}").replace(' ', "_")),
        },
    }
}

/// `f`'s outcome, a panic landing as a defect.
fn guarded(f: impl FnOnce() -> Out) -> Out {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(o) => o,
        Err(_) => Out::Differs("panic".to_owned()),
    }
}

/// `Ok` runs, `Err` is the case's outcome.
fn go(f: impl FnOnce() -> Result<Out, Out>) -> Out {
    f().unwrap_or_else(|o| o)
}

fn case(cs: &mut Vec<Case>, id: impl Into<String>, f: impl Fn() -> Out + Send + Sync + 'static) {
    cs.push(Case {
        id: id.into(),
        run: Box::new(f),
    });
}

// ---------------------------------------------------------------------------------------
// The cases

const ABC: f64 = 6000.0;

/// The 30 x 20 x 10 block at the origin.
fn block() -> Brep {
    bx([0.0; 3], [30.0, 20.0, 10.0])
}

/// A block's rounded edge removes `(1 - pi/4) r^2` per unit length.
fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

fn blend_rs(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    // rounds_and_chamfers_take_their_closed_forms
    let top_front = [15.0, 0.0, 10.0];
    for (row, tol) in [
        ("round", 1e-9),
        ("chamfer", 1e-9),
        ("chord", 1e-8),
        ("curvature", 1e-6),
    ] {
        case(
            cs,
            format!("{f}::rounds_and_chamfers_take_their_closed_forms#{row}"),
            move || {
                go(|| {
                    let b = block();
                    let e = edge_at(&b, top_front)?;
                    let (ask, truth) = match row {
                        "round" => (round(&[e], 2.0), ABC - spandrel(2.0) * 30.0),
                        "chamfer" => (chamfer(&[e], 2.0), ABC - 2.0 * 30.0),
                        "chord" => (
                            chord(&[e], 2.0 * 2.0_f64.sqrt()),
                            ABC - spandrel(2.0) * 30.0,
                        ),
                        _ => (curvature(&[e], 2.0), ABC - spandrel(2.0) * 30.0),
                    };
                    Ok(blend(
                        &b,
                        &[ask],
                        &BlendOptions::default(),
                        &Want::Volume(truth, tol),
                    ))
                })
            },
        );
    }

    // a_block_s_rounds_between_planes_take_their_closed_forms
    let r = 2.0;
    let corner = 1.0 - PI / 6.0;
    let id = format!("{f}::a_block_s_rounds_between_planes_take_their_closed_forms");
    case(cs, format!("{id}#one_edge"), move || {
        go(|| {
            let b = block();
            let e = edge_at(&b, top_front)?;
            Ok(blend(
                &b,
                &[round(&[e], r)],
                &BlendOptions::default(),
                &Want::Volume(ABC - spandrel(r) * 30.0, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#every_edge"), move || {
        go(|| {
            let (a, bb, c) = (30.0, 20.0, 10.0);
            let b = block();
            let mut picks = Vec::new();
            for y in [0.0, bb] {
                for z in [0.0, c] {
                    picks.push([a / 2.0, y, z]);
                }
            }
            for x in [0.0, a] {
                for z in [0.0, c] {
                    picks.push([x, bb / 2.0, z]);
                }
                for y in [0.0, bb] {
                    picks.push([x, y, c / 2.0]);
                }
            }
            let es = edges_at(&b, &picks)?;
            let lengths = 4.0 * (a + bb + c - 6.0 * r);
            let want = ABC - spandrel(r) * lengths - 8.0 * corner * r * r * r;
            Ok(blend(
                &b,
                &[round(&es, r)],
                &BlendOptions::default(),
                &Want::Volume(want, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#concave_edge_of_an_l"), move || {
        go(|| {
            let ell = minus(
                &bx([0.0; 3], [40.0, 30.0, 20.0]),
                &bx([20.0, 15.0, -1.0], [21.0, 16.0, 22.0]),
            );
            let e = edge_at(&ell, [20.0, 15.0, 10.0])?;
            Ok(blend(
                &ell,
                &[round(&[e], r)],
                &BlendOptions::default(),
                &Want::Volume(18000.0 + spandrel(r) * 20.0, 1e-9),
            ))
        })
    });

    // three_rounds_meet_at_a_corner_filled_set_back_or_open (the ball corner)
    let id = format!("{f}::three_rounds_meet_at_a_corner_filled_set_back_or_open");
    let corner_edges = [[15.0, 20.0, 10.0], [30.0, 10.0, 10.0], [30.0, 20.0, 5.0]];
    let ball_vol =
        ABC - spandrel(2.0) * ((30.0 - 2.0) + (20.0 - 2.0) + (10.0 - 2.0)) - corner * 8.0;
    case(cs, format!("{id}#filled"), move || {
        go(|| {
            let b = block();
            let es = edges_at(&b, &corner_edges)?;
            Ok(blend(
                &b,
                &[round(&es, 2.0)],
                &BlendOptions::default(),
                &Want::Volume(ball_vol, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#set_back"), move || {
        go(|| {
            let b = block();
            let es = edges_at(&b, &corner_edges)?;
            let v = vertex_at(&b, [30.0, 20.0, 10.0])?;
            let opts = BlendOptions {
                setbacks: set_back(&b, &es, v, 3.0),
                ..BlendOptions::default()
            };
            Ok(blend(
                &b,
                &[round(&es, 2.0)],
                &opts,
                &Want::Volume(ball_vol, 1e-3),
            ))
        })
    });

    // neighbouring_unequal_chamfers_build_in_either_history_order
    let id = format!("{f}::neighbouring_unequal_chamfers_build_in_either_history_order");
    for scale in [1.0, 0.5, 2.0] {
        for flip_angle in [true, false] {
            for flip_distances in [false, true] {
                for reverse in [false, true] {
                    let name = format!(
                        "{id}#s{scale}_fa{}_fd{}_rev{}",
                        u8::from(flip_angle),
                        u8::from(flip_distances),
                        u8::from(reverse)
                    );
                    case(cs, name, move || {
                        go(|| neighbouring(scale, flip_angle, flip_distances, reverse))
                    });
                }
            }
        }
    }

    // a_full_round_whose_rails_meet_along_part_of_one_of_them (#19502, row BL23)
    let id = format!("{f}::a_full_round_whose_rails_meet_along_part_of_one_of_them");
    let parts: [(&[f64], f64, f64); 2] = [(&[-1.0], 1200.0, 51.0), (&[-1.0, 50.0], 1400.0, 52.0)];
    for (plates, v0, top) in parts {
        for reversed in [false, true] {
            for r in [0.25, 0.4999, 0.5] {
                let name = format!("{id}#p{}_rev{}_r{r}", plates.len(), u8::from(reversed));
                case(cs, name, move || {
                    go(|| {
                        let mut b = bx([0.0, 0.0, 9.0], [50.0, 20.0, 1.0]);
                        for &x in plates {
                            b = union(&b, &bx([x, 0.0, 0.0], [1.0, 20.0, 10.0]));
                        }
                        let mut es = edges_at(&b, &[[25.0, 0.0, 10.0], [25.0, 0.0, 9.0]])?;
                        if reversed {
                            es.reverse();
                        }
                        let want = v0 - (1.0 - PI / 4.0) * r * r * (top + 50.0);
                        Ok(blend(
                            &b,
                            &[round(&es, r)],
                            &BlendOptions::default(),
                            &Want::Volume(want, 1e-9),
                        ))
                    })
                });
            }
        }
    }
}

type Ask<'a> = &'a dyn Fn(&Brep) -> Result<BlendAsk, Out>;
type Row = (&'static str, fn() -> Brep, [f64; 3], f64);

/// The pin's `neighbouring_chamfer_measures` volume: two chamfers on neighbouring edges of a
/// cube of side `l`, the overlap of the two removed prisms integrated over depth.
fn neighbouring_volume(l: f64, a: f64, b: f64, c: f64, d: f64) -> f64 {
    let m = b.min(d);
    let overlap = a * c * (m - m * m * (1.0 / b + 1.0 / d) / 2.0 + m * m * m / (3.0 * b * d));
    l * l * l - l * a * b / 2.0 - l * c * d / 2.0 + overlap
}

fn neighbouring(
    scale: f64,
    flip_angle: bool,
    flip_distances: bool,
    reverse: bool,
) -> Result<Out, Out> {
    let b0 = bx([0.0; 3], [10.0 * scale; 3]);
    let angle_edge = [5.0 * scale, 0.0, 10.0 * scale];
    let dist_edge = [10.0 * scale, 5.0 * scale, 10.0 * scale];
    let angle_ask = |b: &Brep| {
        let e = edge_at(b, angle_edge)?;
        chamfer_facing(
            b,
            e,
            scale,
            Second::Angle(PI / 6.0),
            [0.0, 0.0, if flip_angle { -1.0 } else { 1.0 }],
        )
    };
    let dist_ask = |b: &Brep| {
        let e = edge_at(b, dist_edge)?;
        chamfer_facing(
            b,
            e,
            scale,
            Second::Distance(3.0 * scale),
            [0.0, 0.0, if flip_distances { -1.0 } else { 1.0 }],
        )
    };
    // the second chamfer is asked of the body the first built, its edge found again by position
    let (first, second): (Ask, Ask) = if reverse {
        (&dist_ask, &angle_ask)
    } else {
        (&angle_ask, &dist_ask)
    };
    let ask1 = first(&b0)?;
    let b1 = match blend_body(&b0, &[ask1], &BlendOptions::default()) {
        Ok(b) => b,
        Err(Ok(e)) => return Ok(landed(&e)),
        Err(Err(o)) => return Err(o),
    };
    let ask2 = second(&b1)?;
    let depth = scale * (PI / 6.0).tan();
    let (a, front) = if flip_angle {
        (depth, scale)
    } else {
        (scale, depth)
    };
    let (c, right) = if flip_distances {
        (3.0 * scale, scale)
    } else {
        (scale, 3.0 * scale)
    };
    let want = neighbouring_volume(10.0 * scale, a, front, c, right);
    Ok(blend(
        &b1,
        &[ask2],
        &BlendOptions::default(),
        &Want::Volume(want, 1e-9),
    ))
}

/// The ball-corner and chamfer-corner cases of `wr697_ball_corner.rs`.
fn ball_corner(cs: &mut Vec<Case>) {
    use scx_blend::ChamferCorner;
    let f = "wr697_ball_corner.rs";
    let box_edges = [[20.0, 30.0, 20.0], [40.0, 15.0, 20.0], [40.0, 30.0, 10.0]];
    case(
        cs,
        format!("{f}::box_corner_is_the_balls_octant"),
        move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                let es = edges_at(&b, &box_edges)?;
                let r: f64 = 3.0;
                let want = 24000.0 - spandrel(r) * (90.0 - 3.0 * r) - r * r * r * (1.0 - PI / 6.0);
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    let pocket = || {
        minus(
            &bx([0.0; 3], [40.0, 30.0, 20.0]),
            &bx([10.0, 10.0, 10.0], [20.0, 10.0, 11.0]),
        )
    };
    let pocket_edges = [[20.0, 10.0, 10.0], [10.0, 15.0, 10.0], [10.0, 10.0, 15.0]];
    case(
        cs,
        format!("{f}::pocket_corner_is_the_balls_octant"),
        move || {
            go(|| {
                let b = pocket();
                let es = edges_at(&b, &pocket_edges)?;
                let r: f64 = 2.0;
                let want = 22000.0 + spandrel(r) * (40.0 - 3.0 * r) + r * r * r * (1.0 - PI / 6.0);
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    // chamfers of distance d[i] on edges at the given points, the corner as asked
    fn chamfers(
        b: &Brep,
        at: &[[f64; 3]],
        d: &[f64],
        corner: ChamferCorner,
        want: f64,
    ) -> Result<Out, Out> {
        let es = edges_at(b, at)?;
        let asks: Vec<BlendAsk> = es.iter().zip(d).map(|(e, d)| chamfer(&[*e], *d)).collect();
        let opts = BlendOptions {
            chamfer_corner: corner,
            ..BlendOptions::default()
        };
        Ok(blend(b, &asks, &opts, &Want::Volume(want, 1e-9)))
    }
    let dd = std::f64::consts::FRAC_1_SQRT_2;
    for (name, corner, want) in [
        (
            "cube_corners_are_exact_mitres",
            ChamferCorner::Mitre,
            7940.0 + 1.5 * 2.0_f64.sqrt(),
        ),
        (
            "cube_corners_are_exact_facets",
            ChamferCorner::Facet,
            7940.0 + 4.0 / 3.0 * 2.0_f64.sqrt(),
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let b = bx([0.0; 3], [20.0, 20.0, 20.0]);
                let es: Vec<EdgeId> = b.edges().map(|e| e.id()).collect();
                let opts = BlendOptions {
                    chamfer_corner: corner,
                    ..BlendOptions::default()
                };
                Ok(blend(
                    &b,
                    &[chamfer(&es, dd)],
                    &opts,
                    &Want::Volume(want, 1e-9),
                ))
            })
        });
    }
    for (name, corner, want) in [
        (
            "unequal_chamfers_at_a_corner_mitre",
            ChamferCorner::Mitre,
            24000.0 - 354.75,
        ),
        (
            "unequal_chamfers_at_a_corner_facet",
            ChamferCorner::Facet,
            24000.0 - 354.75 - 1.25,
        ),
        (
            "per_edge_linear_chamfers_at_a_corner_are_the_mitre",
            ChamferCorner::Mitre,
            24000.0 - 354.75,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                chamfers(&b, &box_edges, &[2.0, 3.0, 4.0], corner, want)
            })
        });
    }
    for (name, corner, want) in [
        (
            "pocket_floor_corner_concave_mitre",
            ChamferCorner::Mitre,
            22000.0 + 1447.0 / 12.0,
        ),
        (
            "pocket_floor_corner_concave_facet",
            ChamferCorner::Facet,
            22000.0 + 364.0 / 3.0,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| chamfers(&pocket(), &pocket_edges, &[3.0, 2.0, 2.0], corner, want))
        });
    }
    // a mitre point outside the corner: refused (the pin names the size that fits)
    for (name, corner) in [
        ("mitre", ChamferCorner::Mitre),
        ("facet", ChamferCorner::Facet),
    ] {
        case(
            cs,
            format!("{f}::a_mitre_point_outside_the_corner_is_refused_with_its_fit#{name}"),
            move || {
                go(|| {
                    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                    let es = edges_at(&b, &box_edges)?;
                    let asks: Vec<BlendAsk> = es
                        .iter()
                        .zip([1.0, 1.0, 3.0])
                        .map(|(e, d)| chamfer(&[*e], d))
                        .collect();
                    let opts = BlendOptions {
                        chamfer_corner: corner,
                        ..BlendOptions::default()
                    };
                    Ok(blend(&b, &asks, &opts, &Want::Refusal))
                })
            },
        );
    }
}

/// The chord in an inside corner of `blend_bead_section.rs`: an equal chamfer of 5 along the
/// corner edge adds the triangle `d^2 sin(alpha) / 2` per unit length.
fn bead_chords(cs: &mut Vec<Case>) {
    let f = "blend_bead_section.rs";
    for (name, alpha) in [
        (
            "the_chord_in_a_square_inside_corner_adds_its_triangle",
            PI / 2.0,
        ),
        (
            "the_chord_in_a_sixty_degree_inside_corner_adds_its_triangle",
            PI / 3.0,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let (arm, reach, length) = (10.0, 40.0, 100.0);
                let (s, c) = alpha.sin_cos();
                let u = (c, s);
                let n = (-s, c);
                let t = (-arm - arm * n.1) / u.1;
                let outer = (arm * n.0 + t * u.0, -arm);
                let pts = [
                    (0.0, 0.0),
                    (reach, 0.0),
                    (reach, -arm),
                    outer,
                    (reach * u.0 + arm * n.0, reach * u.1 + arm * n.1),
                    (reach * u.0, reach * u.1),
                ];
                let area: f64 = (0..pts.len())
                    .map(|i| {
                        let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                        a.0 * b.1 - b.0 * a.1
                    })
                    .sum::<f64>()
                    .abs()
                    / 2.0;
                let body = prism(&pts, 0.0, length);
                let e = edge_at(&body, [0.0, 0.0, length / 2.0])?;
                let want = area * length + 25.0 * alpha.sin() / 2.0 * length;
                Ok(blend(
                    &body,
                    &[chamfer(&[e], 5.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-6),
                ))
            })
        });
    }
}

/// Rounds one after another, each edge found again by position on what the last built.
fn sequence(body: &Brep, steps: &[([f64; 3], f64)], want: &Want) -> Out {
    let mut b = body.clone();
    for (k, (at, r)) in steps.iter().enumerate() {
        let e = match edge_at(&b, *at) {
            Ok(e) => e,
            Err(o) => return o,
        };
        let ask = [round(&[e], *r)];
        if k + 1 == steps.len() {
            return blend(&b, &ask, &BlendOptions::default(), want);
        }
        match blend_body(&b, &ask, &BlendOptions::default()) {
            Ok(n) => b = n,
            Err(Ok(e)) => return landed(&e),
            Err(Err(o)) => return o,
        }
    }
    Out::Unsupported("no steps".to_owned())
}

/// The cases of `tangent_rollover.rs` on an L step or a block whose rim is rounded first.
fn rollover(cs: &mut Vec<Case>) {
    let f = "tangent_rollover.rs";
    let length = 10.0;
    // the concave round r at the wall's foot of the step w wide, after a rim round r1
    let added = move |a: f64, r1: f64, r: f64| -> f64 {
        if r <= a {
            return r * r * (1.0 - PI / 4.0);
        }
        let c = ((r + r1).powi(2) - (r - a).powi(2)).sqrt() - r1;
        let t1 = (c + r1).atan2(r - a);
        let s0 = t1 - PI;
        let arc = |cx: f64, cy: f64, rad: f64, from: f64, to: f64| {
            0.5 * (rad * rad * (to - from) + cx * rad * (to.sin() - from.sin())
                - cy * rad * (to.cos() - from.cos()))
        };
        (arc(a, -r1, r1, PI / 2.0, t1) + arc(r, c, r, s0, -PI)).abs()
    };
    let removed = move |a: f64, r1: f64, r: f64| -> f64 {
        if r <= a {
            return r * r * (1.0 - PI / 4.0);
        }
        let c = ((r1 - r).powi(2) - (r - a).powi(2)).sqrt() - r1;
        let t = (c + r1).atan2(r - a);
        let arc = |cx: f64, cy: f64, rad: f64, from: f64, to: f64| {
            0.5 * (rad * rad * (to - from) + cx * rad * (to.sin() - from.sin())
                - cy * rad * (to.cos() - from.cos()))
        };
        (arc(a, -r1, r1, PI / 2.0, t) + arc(r, c, r, t, PI)).abs()
    };
    let step = move |w: f64| {
        union(
            &bx([-10.0, -5.0, 0.0], [10.0 + w, 5.0, length]),
            &bx([-10.0, 0.0, 0.0], [10.0, 10.0, length]),
        )
    };
    let mut rows: Vec<(String, f64, f64, f64, bool)> = Vec::new();
    for (w, r1, r) in [(3.0, 2.0, 1.0), (3.0, 2.0, 0.5), (3.0, 0.0, 2.0)] {
        rows.push((
            format!("controls_build_exactly#{w}_{r1}_{r}"),
            w,
            r1,
            r,
            false,
        ));
    }
    for (w, r1, r) in [
        (3.0, 2.0, 1.1),
        (3.0, 2.0, 1.5),
        (3.0, 2.0, 2.0),
        (3.0, 2.0, 3.0),
        (2.0, 1.0, 2.0),
    ] {
        rows.push((
            format!("full_length_rollover_builds#{w}_{r1}_{r}"),
            w,
            r1,
            r,
            false,
        ));
    }
    for (name, w, r1, r, _) in rows {
        case(cs, format!("{f}::{name}"), move || {
            let mut steps = Vec::new();
            if r1 > 0.0 {
                steps.push(([w, 0.0, length / 2.0], r1));
            }
            steps.push(([0.0, 0.0, length / 2.0], r));
            let base = (10.0 + w) * 5.0 * length + 10.0 * 10.0 * length;
            let want = base - length * r1 * r1 * (1.0 - PI / 4.0) + length * added(w - r1, r1, r);
            sequence(&step(w), &steps, &Want::Volume(want, 1e-6 / want))
        });
    }
    for (w, r1, r) in [
        (3.0, 2.0, 1.1),
        (3.0, 2.0, 1.3),
        (3.0, 2.0, 1.4),
        (4.0, 3.0, 1.5),
        (4.0, 3.0, 1.8),
        (3.0, 2.0, 0.8),
    ] {
        case(
            cs,
            format!("{f}::full_length_convex_rollover_builds#{w}_{r1}_{r}"),
            move || {
                let b = bx([0.0, -10.0, 0.0], [w, 10.0, length]);
                let want = w * 10.0 * length
                    - length * r1 * r1 * (1.0 - PI / 4.0)
                    - length * removed(w - r1, r1, r);
                sequence(
                    &b,
                    &[([w, 0.0, length / 2.0], r1), ([0.0, 0.0, length / 2.0], r)],
                    &Want::Volume(want, 3e-3 / want),
                )
            },
        );
    }
    for (w, r1, r) in [(3.0, 1.0, 2.5), (3.0, 2.0, 2.4)] {
        case(
            cs,
            format!(
                "{f}::a_convex_round_larger_than_the_round_beyond_is_not_rolled_over#{w}_{r1}_{r}"
            ),
            move || {
                let b = bx([0.0, -10.0, 0.0], [w, 10.0, length]);
                sequence(
                    &b,
                    &[([w, 0.0, length / 2.0], r1), ([0.0, 0.0, length / 2.0], r)],
                    &Want::Refusal,
                )
            },
        );
    }
    onto_sharp_rims(cs, step);
}

/// The concave rounds wider than their narrow face that roll on its sharp far rim (pin
/// edge-support series, row LP1-NG2): the ball touches the wall and passes through the rim,
/// the fill turned (Pappus) or extruded over the section the test writes in closed form.
fn onto_sharp_rims(cs: &mut Vec<Case>, step: impl Fn(f64) -> Brep + Send + Sync + 'static) {
    let f = "tangent_rollover.rs";
    case(
        cs,
        format!("{f}::a_round_wider_than_a_step_rolls_on_the_step_s_sharp_rim"),
        || {
            go(|| {
                let b = union(
                    &cyl([0.0, 0.0, 0.0], 7.0, 10.0),
                    &cyl([0.0, 0.0, 10.0], 5.5, 20.0),
                );
                let e = edge_at(&b, [5.5, 0.0, 10.0])?;
                // the section: the wall r = 5.5 for z 10..zc, the ball's arc (centre
                // (15.5, zc), radius 10, zc = 10 + s, s = sqrt(27.75)) down to the rim
                // (7, 10), the step's top back to the wall; its first moment about the axis
                // is 84.5 s - 387.5 pi + 775 asin(0.85)
                let s = 27.75_f64.sqrt();
                let fill = 2.0 * PI * (84.5 * s - 387.5 * PI + 775.0 * 0.85_f64.asin());
                let want = PI * 49.0 * 10.0 + PI * 30.25 * 20.0 + fill;
                Ok(blend(
                    &b,
                    &[round(&[e], 10.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9 / want),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_round_wider_than_a_counterbore_floor_rolls_on_the_hole_s_sharp_rim"),
        || {
            go(|| {
                let (wall, rim, r) = (7.0_f64, 5.5_f64, 3.0_f64);
                let b = minus(
                    &minus(
                        &cyl([0.0, 0.0, 0.0], 12.0, 20.0),
                        &cyl([0.0, 0.0, 10.0], wall, 20.0),
                    ),
                    &cyl([0.0, 0.0, -5.0], rim, 30.0),
                );
                let before = PI * 144.0 * 20.0 - PI * wall * wall * 10.0 - PI * rim * rim * 10.0;
                let on_wall = wall * std::f64::consts::FRAC_1_SQRT_2;
                let e = edge_at(&b, [on_wall, on_wall, 10.0])?;
                // the section: the floor from the rim to the wall, the wall up to the ball's
                // contact (height s), the ball's arc (centre (wall - r, 10 + s)) down to the
                // rim; its first moment about the axis is the boundary integral of rho^2/2 dz
                let reach = wall - rim - r;
                let s = (r * r - reach * reach).sqrt();
                let c = wall - r;
                let theta = (s / -reach).atan();
                let arc = 0.5
                    * r
                    * (c * c * theta.sin()
                        + 2.0 * c * r * (theta / 2.0 + (2.0 * theta).sin() / 4.0)
                        + r * r * (theta.sin() - theta.sin().powi(3) / 3.0));
                let want = before + 2.0 * PI * (0.5 * wall * wall * s - arc);
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9 / want),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_round_wider_than_a_strip_rolls_on_the_strip_s_sharp_rim"),
        move || {
            go(|| {
                let (w, r, length) = (1.5, 3.0, 10.0);
                let b = step(w);
                let e = edge_at(&b, [0.0, 0.0, length / 2.0])?;
                // the section: x in 0..w under the ball's lower arc, centre (r, c),
                // c^2 = r^2 - (r - w)^2
                let c = (r * r - (r - w) * (r - w)).sqrt();
                let area = w * c - (4.5 * PI / 3.0 - 0.75 * c);
                let want = 1575.0 + length * area;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9 / want),
                ))
            })
        },
    );
}

/// The plate of `blends_turn_round_a_shallow_sharp_corner`: 2 thick, its top outline 50 along
/// x and then 40 turning `kink` degrees (towards the plate for `convex`), with the two top
/// edges' midpoints and the plate's volume.
fn shallow_corner_plate(kink: f64, convex: bool) -> (Brep, [[f64; 3]; 2], f64) {
    let t = if convex { -kink } else { kink }.to_radians();
    let (u, n) = ([t.cos(), t.sin()], [t.sin(), -t.cos()]);
    let p = [
        (0.0, 0.0),
        (50.0, 0.0),
        (50.0 + 40.0 * u[0], 40.0 * u[1]),
        (50.0 + 40.0 * u[0] + 30.0 * n[0], 40.0 * u[1] + 30.0 * n[1]),
        (0.0, -30.0),
    ];
    let area: f64 = (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        .abs()
        / 2.0;
    let edges = [[25.0, 0.0, 2.0], [50.0 + 20.0 * u[0], 20.0 * u[1], 2.0]];
    (prism(&p, 0.0, 2.0), edges, area * 2.0)
}

fn shallow(cs: &mut Vec<Case>) {
    let sets: [(&str, &[f64]); 3] = [
        (
            "blends_turn_round_a_shallow_sharp_corner",
            &[0.5, 1.5, 3.0, 6.0],
        ),
        (
            "blends_turn_round_a_corner_a_ten_thousandth_of_a_degree_off_straight",
            &[1e-5, 5e-5, 1e-4, 2e-4, 3e-4],
        ),
        (
            "blends_join_at_a_near_straight_corner_only_within_the_vertex_check",
            &[1e-3, 1.14e-3, 1.15e-3, 1.5e-3, 2e-3, 3e-3, 5e-3, 1e-2],
        ),
    ];
    for (name, kinks) in sets {
        for &kink in kinks {
            for convex in [true, false] {
                for kind in ["round", "chamfer"] {
                    let id = format!(
                        "blend.rs::{name}#k{kink}_{}_{kind}",
                        if convex { "convex" } else { "concave" }
                    );
                    case(cs, id, move || {
                        go(|| {
                            let (b, at, before) = shallow_corner_plate(kink, convex);
                            let es = edges_at(&b, &at)?;
                            let (a, m, ask) = if kind == "round" {
                                (1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0, round(&es, 1.0))
                            } else {
                                (0.5, 1.0 / 6.0, chamfer(&es, 1.0))
                            };
                            // the mitre's corner, but for rounds turning across the concave
                            // side edge the rolling ball's (row PF505): the spandrel turned
                            // `kink` about the edge, its centroid `x` off it (Pappus)
                            let x = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
                            let corner = match (convex, kind) {
                                (false, "round") => a * kink.to_radians() * x,
                                _ => 2.0 * m * (kink.to_radians() / 2.0).tan(),
                            };
                            let off = 90.0 * a + if convex { -corner } else { corner };
                            Ok(blend(
                                &b,
                                &[ask],
                                &BlendOptions::default(),
                                &Want::Volume(before - off, 1e-6 * off.max(1.0) / (before - off)),
                            ))
                        })
                    });
                }
            }
        }
    }
    // a_rim_round_runs_through_a_near_tangent_corner
    for r in [1.5, 3.0] {
        case(
            cs,
            format!("blend.rs::a_rim_round_runs_through_a_near_tangent_corner#r{r}"),
            move || {
                go(|| {
                    let t = (-3.8_f64).to_radians();
                    let p = [
                        (0.0, 0.0),
                        (40.0, 0.0),
                        (40.0 + 40.0 * t.cos(), 40.0 * t.sin()),
                        (0.0, -30.0),
                    ];
                    let side = |i: usize| {
                        let (a, b) = (p[i], p[(i + 1) % 4]);
                        (b.0 - a.0, b.1 - a.1)
                    };
                    let len = |v: (f64, f64)| (v.0 * v.0 + v.1 * v.1).sqrt();
                    let perimeter: f64 = (0..4).map(|i| len(side(i))).sum();
                    let half_turns: f64 = (0..4)
                        .map(|i| {
                            let (a, b) = (side((i + 3) % 4), side(i));
                            let cos = (a.0 * b.0 + a.1 * b.1) / (len(a) * len(b));
                            (cos.acos() / 2.0).tan()
                        })
                        .sum();
                    let area = 0.5
                        * (0..4)
                            .map(|i| {
                                let (a, b) = (p[i], p[(i + 1) % 4]);
                                a.0 * b.1 - b.0 * a.1
                            })
                            .sum::<f64>()
                            .abs();
                    let b = prism(&p, 0.0, 5.0);
                    let at: Vec<[f64; 3]> = (0..4)
                        .map(|i| {
                            let (a, c) = (p[i], p[(i + 1) % 4]);
                            [(a.0 + c.0) / 2.0, (a.1 + c.1) / 2.0, 5.0]
                        })
                        .collect();
                    let es = edges_at(&b, &at)?;
                    let off = (1.0 - PI / 4.0) * r * r * perimeter
                        - 2.0 * (5.0 / 6.0 - PI / 4.0) * r.powi(3) * half_turns;
                    let before = 5.0 * area;
                    Ok(blend(
                        &b,
                        &[round(&es, r)],
                        &BlendOptions::default(),
                        &Want::Volume(before - off, 1e-9 * off / (before - off)),
                    ))
                })
            },
        );
    }
}

/// The face `edge_faces_along` lists first for `dir`, a chamfer's leg measured along it.
fn first_listed(body: &Brep, e: EdgeId, dir: [f64; 3]) -> Result<scx_brep::FaceId, Out> {
    edge_faces_along(
        body,
        e,
        Vec3::new(dir[0], dir[1], dir[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|p| p[0].0)
    .map_err(|w| Out::Refused(format!("edge_faces_along {}", w.name())))
}

fn tolerances_and_refusals(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    let top_front = [15.0, 0.0, 10.0];
    let id = format!("{f}::a_chamfer_angle_past_the_other_face_is_refused_naming_its_bound");
    let rows: Vec<Row> = vec![
        (
            "cylinder_rim",
            || cyl([0.0; 3], 10.0, 20.0),
            [0.0, 10.0, 20.0],
            1.580_797_063_408_824,
        ),
        ("block_at_the_bound", block, top_front, PI / 2.0),
        ("block_past_the_bound", block, top_front, 0.75 * PI),
        (
            "frustum_base",
            || {
                scx_make::cone(
                    &frame(0.0, 0.0, 0.0),
                    [mm(10.0), mm(5.0)],
                    mm(5.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .body
            },
            [0.0, 10.0, 0.0],
            2.5,
        ),
    ];
    for (name, body, at, angle) in rows {
        case(cs, format!("{id}#{name}"), move || {
            go(|| {
                let b = body();
                let e = edge_at(&b, at)?;
                let along = first_listed(&b, e, [0.0, 0.0, -1.0])?;
                let ask = BlendAsk {
                    edges: vec![e],
                    size: Size::Chamfer(Chamfer::DistanceAngle {
                        distance: mm(2.0),
                        angle,
                        along,
                    }),
                    section: Section::Chord,
                };
                Ok(blend(&b, &[ask], &BlendOptions::default(), &Want::Refusal))
            })
        });
    }

    // chamfers_by_sides_take_the_face_facing_a_direction and _the_face_asked: 1 and 3 legs
    for (name, dir) in [
        ("up", [0.0, 0.0, 1.0]),
        ("toward_the_front", [0.0, -1.0, 0.0]),
    ] {
        case(
            cs,
            format!("{f}::chamfers_by_sides_take_the_face_facing_a_direction#{name}"),
            move || {
                go(|| {
                    let b = block();
                    let e = edge_at(&b, top_front)?;
                    let ask = chamfer_facing(&b, e, 1.0, Second::Distance(3.0), dir)?;
                    Ok(blend(
                        &b,
                        &[ask],
                        &BlendOptions::default(),
                        &Want::Volume(ABC - 45.0, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::chamfers_by_sides_take_the_face_asked#angle_45"),
        move || {
            go(|| {
                let b = block();
                let e = edge_at(&b, top_front)?;
                let ask = chamfer_facing(&b, e, 2.0, Second::Angle(PI / 4.0), [0.0, 0.0, 1.0])?;
                Ok(blend(
                    &b,
                    &[ask],
                    &BlendOptions::default(),
                    &Want::Volume(ABC - 60.0, 1e-9),
                ))
            })
        },
    );

    // a wall 2 thick, both top edges rounded or chamfered 1.5. The pin refuses both naming the
    // fit (`TooLarge`); rule B (row PF3326, ruled by the owner 12-13; chamfers row PF3953, 12-14)
    // builds the two blends' `A ∩ B` where no one-after-the-other body exists: the wall less the
    // union of the two corner sections, 571.876557235 (t_fillets `TRUTHS`,
    // `pt-bd0da9f55677d1b6`), or of the two chamfer triangles, a ridge along the top's middle,
    // 600 - 30 (1.5² - 1² / 4) = 540 (`pt-f38950df50bcefe4`)
    let wall = || bx([0.0; 3], [30.0, 2.0, 10.0]);
    let wall_edges = [[15.0, 0.0, 10.0], [15.0, 2.0, 10.0]];
    case(
        cs,
        format!("{f}::a_round_larger_than_its_faces_is_refused_with_the_size_that_fits"),
        move || {
            go(|| {
                let b = wall();
                let es = edges_at(&b, &wall_edges)?;
                Ok(blend(
                    &b,
                    &[round(&es, 1.5)],
                    &BlendOptions::default(),
                    &Want::Volume(571.876_557_235, 1e-8),
                ))
            })
        },
    );
    let id = format!("{f}::a_chamfer_too_large_is_refused_with_the_distance_that_builds");
    case(cs, format!("{id}#asked"), move || {
        go(|| {
            let b = wall();
            let es = edges_at(&b, &wall_edges)?;
            Ok(blend(
                &b,
                &[chamfer(&es, 1.5)],
                &BlendOptions::default(),
                &Want::Volume(540.0, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#fit"), move || {
        go(|| {
            let b = wall();
            let es = edges_at(&b, &wall_edges)?;
            Ok(blend(
                &b,
                &[chamfer(&es, 1.0 - 1e-6)],
                &BlendOptions::default(),
                &Want::Volume(600.0 - 30.0 * (1.0 - 1e-6) * (1.0 - 1e-6), 1e-9),
            ))
        })
    });

    // a_round_too_small_to_change_the_part_is_refused: a crease of atan(0.0875)
    let crease = || {
        prism(
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (20.0, 0.875),
                (20.0, 10.0),
                (0.0, 10.0),
            ],
            0.0,
            5.0,
        )
    };
    let id = format!("{f}::a_round_too_small_to_change_the_part_is_refused");
    case(cs, format!("{id}#1e-4"), move || {
        go(|| {
            let b = crease();
            let e = edge_at(&b, [10.0, 0.0, 2.5])?;
            Ok(blend(
                &b,
                &[round(&[e], 1e-4)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    case(cs, format!("{id}#0.5"), move || {
        go(|| {
            let b = crease();
            let e = edge_at(&b, [10.0, 0.0, 2.5])?;
            let theta = 0.0875_f64.atan();
            let area: f64 = 200.0 - 0.5 * 10.0 * 0.875;
            let want = 5.0 * (area - 0.25 * ((theta / 2.0).tan() - theta / 2.0));
            Ok(blend(
                &b,
                &[round(&[e], 0.5)],
                &BlendOptions::default(),
                &Want::Volume(want, 1e-7),
            ))
        })
    });
}

/// A post on a plate, with the aperture cut that starts at the shared end of the foot edges.
fn post_foot(cutout: bool) -> Brep {
    let plate = bx([0.0; 3], [50.0, 50.0, 4.0]);
    let post = bx([0.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let joined = union(&plate, &post);
    if cutout {
        minus(&joined, &bx([10.0, 10.0, -1.0], [5.0, 5.0, 6.0]))
    } else {
        joined
    }
}

fn post_feet(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    let feet = [[10.0, 5.0, 4.0], [5.0, 10.0, 4.0]];
    let id = format!("{f}::post_foot_blends_stop_at_a_through_cut_corner");
    for kind in ["chamfer", "round"] {
        for reverse in [false, true] {
            case(
                cs,
                format!("{id}#{kind}_rev{}", u8::from(reverse)),
                move || {
                    go(|| {
                        let b = post_foot(true);
                        let mut es = edges_at(&b, &feet)?;
                        if reverse {
                            es.reverse();
                        }
                        // Test change: D60 mitre (PF5214): the chamfer pair of the rim's
                        // length mitres over the opening's corner, adding the two tetrahedra
                        // of `P`, a cap's feet and `M`, `5^3 / 6` (scx-blend separate_ends,
                        // `Kind::mitre`); the pin builds it flush (docs/12
                        // `chamfers-meeting-at-a-saddle-vertex-not-mitred`)
                        let (ask, section, mitre) = if kind == "chamfer" {
                            (chamfer(&es, 5.0), 12.5, 125.0 / 6.0)
                        } else {
                            (round(&es, 2.0), spandrel(2.0), 0.0)
                        };
                        let want = 50.0 * 50.0 * 4.0 + 3000.0 - 100.0 + 20.0 * section + mitre;
                        Ok(blend(
                            &b,
                            &[ask],
                            &BlendOptions::default(),
                            &Want::Volume(want, 1e-9),
                        ))
                    })
                },
            );
        }
    }
    let id = format!("{f}::post_foot_blends_leave_the_body_intact_when_the_opening_is_too_short");
    for kind in ["chamfer", "round"] {
        case(cs, format!("{id}#{kind}_asked_6"), move || {
            go(|| {
                let b = post_foot(true);
                let es = edges_at(&b, &feet)?;
                let ask = if kind == "chamfer" {
                    chamfer(&es, 6.0)
                } else {
                    round(&es, 6.0)
                };
                Ok(blend(&b, &[ask], &BlendOptions::default(), &Want::Refusal))
            })
        });
        case(cs, format!("{id}#{kind}_fit_5"), move || {
            go(|| {
                let b = post_foot(true);
                let es = edges_at(&b, &feet)?;
                // Test change: D60 mitre (PF5214), as at the through cut's corner
                let (ask, section, mitre) = if kind == "chamfer" {
                    (chamfer(&es, 5.0), 12.5, 125.0 / 6.0)
                } else {
                    (round(&es, 5.0), 25.0 * (1.0 - PI / 4.0), 0.0)
                };
                Ok(blend(
                    &b,
                    &[ask],
                    &BlendOptions::default(),
                    &Want::Volume(12_900.0 + 20.0 * section + mitre, 1e-9),
                ))
            })
        });
    }
}

/// The volume of the tetrahedron `v` with every edge rounded `r` and a ball at every corner:
/// Steiner's formula on the inner tetrahedron, `V k^3 + S k^2 r + M k r^2 + 4 pi r^3 / 3`.
fn tetrahedron_rounded_all_over(v: &[Vec3; 4], r: f64) -> f64 {
    let centre = (v[0] + v[1] + v[2] + v[3]) * 0.25;
    let volume = (v[1] - v[0]).cross(v[2] - v[0]).dot(v[3] - v[0]).abs() / 6.0;
    let faces = [[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    let mut normals = Vec::new();
    let mut area = 0.0;
    for f in faces {
        let n = (v[f[1]] - v[f[0]]).cross(v[f[2]] - v[f[0]]);
        area += 0.5 * n.length();
        let n = n * (1.0 / n.length());
        normals.push(if n.dot(v[f[0]] - centre) < 0.0 { -n } else { n });
    }
    let mut mean = 0.0;
    for i in 0..4 {
        for j in i + 1..4 {
            let shared: Vec<usize> = faces[i]
                .iter()
                .copied()
                .filter(|a| faces[j].contains(a))
                .collect();
            let turn = normals[i].dot(normals[j]).clamp(-1.0, 1.0).acos();
            mean += 0.5 * (v[shared[0]] - v[shared[1]]).length() * turn;
        }
    }
    let rho = 3.0 * volume / area;
    let k = (rho - r) / rho;
    volume * k.powi(3) + area * k * k * r + mean * k * r * r + 4.0 * PI * r.powi(3) / 3.0
}

fn solids(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    let id = format!("{f}::every_edge_of_a_tetrahedron_rounds_to_its_closed_form");
    for (hname, regular) in [("h16.33", false), ("regular", true)] {
        for r in [0.1, 2.0] {
            case(cs, format!("{id}#{hname}_r{r}"), move || {
                go(|| {
                    let base: [[f64; 2]; 3] = [-30.0_f64, 90.0, 210.0].map(|a| {
                        let a = a.to_radians();
                        [16.3 * a.cos(), 16.3 * a.sin()]
                    });
                    let height = if regular {
                        16.3 * 2.0_f64.sqrt()
                    } else {
                        16.33
                    };
                    let v = [
                        Vec3::new(base[0][0], base[0][1], 0.0),
                        Vec3::new(base[1][0], base[1][1], 0.0),
                        Vec3::new(base[2][0], base[2][1], 0.0),
                        Vec3::new(0.0, 0.0, height),
                    ];
                    let corners: Vec<Point3> =
                        v.iter().map(|p| Point3::new(p.x, p.y, p.z)).collect();
                    let rings: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
                    let b = scx_make::polyhedron(
                        &corners,
                        &rings,
                        &mut PlainCx::new().cx(&Document::default()),
                    )
                    .map_err(|e| Out::Unsupported(format!("polyhedron {e:?}").replace(' ', "_")))?
                    .body;
                    let mut picks = Vec::new();
                    for (i, j) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                        let m = (v[i] + v[j]) * 0.5;
                        picks.push([m.x, m.y, m.z]);
                    }
                    let es = edges_at(&b, &picks)?;
                    let want = tetrahedron_rounded_all_over(&v, r);
                    Ok(blend(
                        &b,
                        &[round(&es, r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            });
        }
    }

    // rounds_turn_round_a_boss_edge_mitred_or_swept (the mitred turn), and the chamfer's
    let id = format!("{f}::rounds_turn_round_a_boss_edge_mitred_or_swept");
    let (a, m) = (1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0);
    let boss = || {
        union(
            &bx([0.0; 3], [40.0, 30.0, 10.0]),
            &bx([15.0, 10.0, 10.0], [10.0, 10.0, 5.0]),
        )
    };
    let pocket = || {
        minus(
            &bx([0.0; 3], [40.0, 30.0, 10.0]),
            &bx([10.0, 10.0, 5.0], [20.0, 10.0, 6.0]),
        )
    };
    let base_loop = [
        [20.0, 10.0, 10.0],
        [25.0, 15.0, 10.0],
        [20.0, 20.0, 10.0],
        [15.0, 15.0, 10.0],
    ];
    let floor_loop = [
        [20.0, 10.0, 5.0],
        [30.0, 15.0, 5.0],
        [20.0, 20.0, 5.0],
        [10.0, 15.0, 5.0],
    ];
    case(cs, format!("{id}#boss_mitre"), move || {
        go(|| {
            let b = boss();
            let es = edges_at(&b, &base_loop)?;
            // the pin's default turn, the mitre; scx's is Auto (row PF505)
            Ok(blend(
                &b,
                &[round(&es, 1.0)],
                &BlendOptions {
                    turn: scx_blend::TurnChoice::Mitre,
                    ..BlendOptions::default()
                },
                &Want::Volume(12500.0 + 40.0 * a + 8.0 * m, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#pocket_mitre"), move || {
        go(|| {
            let b = pocket();
            let es = edges_at(&b, &floor_loop)?;
            Ok(blend(
                &b,
                &[round(&es, 1.0)],
                &BlendOptions::default(),
                &Want::Volume(11000.0 + 60.0 * a - 8.0 * m, 1e-9),
            ))
        })
    });
    case(
        cs,
        format!("{f}::auto_turns_are_swept_where_built_and_mitred_where_not#boss_chamfer"),
        move || {
            go(|| {
                let b = boss();
                let es = edges_at(&b, &base_loop)?;
                Ok(blend(
                    &b,
                    &[chamfer(&es, 1.0)],
                    &BlendOptions::default(),
                    &Want::Volume(12500.0 + 40.0 * 0.5 + 8.0 / 6.0, 1e-9),
                ))
            })
        },
    );
    // the swept turn (row PT8b): four horn tori about the boss's upright edges, 2 pi M
    case(
        cs,
        format!("{f}::auto_turns_are_swept_where_built_and_mitred_where_not#boss_swept"),
        move || {
            go(|| {
                let b = boss();
                let es = edges_at(&b, &base_loop)?;
                Ok(blend(
                    &b,
                    &[round(&es, 1.0)],
                    &BlendOptions {
                        turn: scx_blend::TurnChoice::Swept,
                        ..BlendOptions::default()
                    },
                    &Want::Volume(12500.0 + 40.0 * a + 2.0 * PI * m, 1e-9),
                ))
            })
        },
    );
}

/// One step of a sequence of blends on one body, each edge found again by position.
enum Step {
    Round(Vec<[f64; 3]>, f64),
    /// As `Round`, each edge the nearest to its point (within 0.5), as the pin picks.
    RoundNear(Vec<[f64; 3]>, f64),
    /// A linear radius law from `r0` at the end nearest `start` to `r1`.
    Variable([f64; 3], [f64; 3], f64, f64),
}

fn steps(body: &Brep, list: &[Step], want: &Want) -> Out {
    let mut b = body.clone();
    for (k, st) in list.iter().enumerate() {
        let ask = match st {
            Step::Round(at, r) => match edges_at(&b, at) {
                Ok(es) => round(&es, *r),
                Err(o) => return o,
            },
            Step::RoundNear(at, r) => {
                match at
                    .iter()
                    .map(|p| edge_near(&b, *p))
                    .collect::<Result<Vec<_>, _>>()
                {
                    Ok(es) => round(&es, *r),
                    Err(o) => return o,
                }
            }
            Step::Variable(at, start, r0, r1) => {
                let e = match edge_at(&b, *at) {
                    Ok(e) => e,
                    Err(o) => return o,
                };
                let Some(ends) = b.edge(e).map(|x| x.ends()) else {
                    return Out::Unsupported("no_edge".to_owned());
                };
                let s = Point3::new(start[0], start[1], start[2]);
                let dist = |v: VertexId| {
                    b.vertex(v)
                        .map_or(f64::INFINITY, |x| (x.point() - s).length())
                };
                let from = if dist(ends[0]) <= dist(ends[1]) {
                    ends[0]
                } else {
                    ends[1]
                };
                let size = match law(&[*r0, *r1], from) {
                    Ok(z) => z,
                    Err(o) => return o,
                };
                BlendAsk {
                    edges: vec![e],
                    size,
                    section: Section::Circle,
                }
            }
        };
        if k + 1 == list.len() {
            return blend(&b, &[ask], &BlendOptions::default(), want);
        }
        match blend_body(&b, &[ask], &BlendOptions::default()) {
            Ok(n) => b = n,
            Err(Ok(e)) => return landed(&e),
            Err(Err(o)) => return o,
        }
    }
    Out::Unsupported("no_steps".to_owned())
}

/// Files whose bodies are a box, a plate or a stepped block with rounds one after another.
fn ladders(cs: &mut Vec<Case>) {
    // issue_2656_blend_regressions.rs: SolidCraft's closed forms for rounds that run on
    let f = "issue_2656_blend_regressions.rs";
    case(
        cs,
        format!("{f}::ladder_012_variable_round_runs_on_into_the_upright_round"),
        || {
            steps(
                &bx([0.0; 3], [60.0, 40.0, 20.0]),
                &[
                    Step::Round(vec![[60.0, 40.0, 10.0]], 5.0),
                    Step::Variable([27.5, 40.0, 20.0], [0.0, 40.0, 20.0], 1.0, 5.0),
                ],
                &Want::Volume(47_755.125_926, 1e-8),
            )
        },
    );
    case(
        cs,
        format!("{f}::ladder_021_round_runs_on_into_the_earlier_round"),
        || {
            steps(
                &bx([0.0; 3], [60.0, 40.0, 20.0]),
                &[
                    Step::Round(vec![[30.0, 40.0, 20.0]], 5.0),
                    Step::Round(vec![[60.0, 20.0, 20.0]], 3.0),
                    Step::RoundNear(
                        vec![
                            [60.0, 40.0, 7.5],
                            [60.0, 39.791_287_847_477_925, 16.0],
                            [
                                58.931_891_825_700_944,
                                37.559_849_485_548_405,
                                19.294_016_994_391_79,
                            ],
                        ],
                        2.0,
                    ),
                ],
                &Want::Volume(47_589.771_046, 1e-8),
            )
        },
    );
    case(
        cs,
        format!("{f}::rig_1207_round_runs_on_past_the_end_arc"),
        || {
            steps(
                &bx([0.0; 3], [20.0, 20.0, 20.0]),
                &[
                    Step::Round(vec![[10.0, 20.0, 20.0]], 3.0),
                    Step::Round(vec![[0.0, 8.5, 20.0]], 1.0),
                ],
                &Want::Volume(7_957.505_202, 1e-8),
            )
        },
    );
    for r in [2.0, 3.0] {
        case(
            cs,
            format!("{f}::upright_runs_on_into_the_earlier_round#r{r}"),
            move || {
                let want = 36000.0 - (1.0 - PI / 4.0) * (4.0 * 60.0 + r * r * 15.0);
                steps(
                    &bx([0.0; 3], [60.0, 40.0, 15.0]),
                    &[
                        Step::Round(vec![[30.0, 0.0, 15.0]], 2.0),
                        Step::Round(vec![[60.0, 0.0, 7.0]], r),
                    ],
                    &Want::Volume(want, 2.0 / want),
                )
            },
        );
    }

    // round_end_past_side_edge.rs: a stepped block (the pin's x, z as x, y here)
    let f = "round_end_past_side_edge.rs";
    let profile = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 10.0),
        (20.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    let sheared = [
        (12.0, 0.0),
        (52.0, 0.0),
        (42.0, 10.0),
        (22.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    for r in [1.5, 2.5, 3.0, 4.0, 6.0] {
        case(
            cs,
            format!("{f}::a_round_past_its_side_edge_end_is_cut_by_the_end_face#r{r}"),
            move || {
                go(|| {
                    let b = prism(&profile, 0.0, 20.0);
                    let e = edge_at(&b, [10.0, 12.0, 0.0])?;
                    let want = 8800.0 - spandrel(r) * 20.0;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-6 * 8800.0 / want),
                    ))
                })
            },
        );
    }
    for r in [1.5, 3.0] {
        case(
            cs,
            format!("{f}::a_round_past_an_oblique_end_face_is_cut_by_its_plane#r{r}"),
            move || {
                go(|| {
                    let b = prism(&sheared, 0.0, 20.0);
                    let e = edge_at(&b, [10.0, 12.0, 0.0])?;
                    let block = (40.0 * 10.0 + 20.0 * 2.0) * 20.0;
                    let want = block - spandrel(r) * 20.0;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-6 * block / want),
                    ))
                })
            },
        );
    }

    // round_past_its_wall_on_the_continued_wall.rs: since #30567 (row PF3892) a round past
    // its wall keeps the wall's far edge; rolling past (`EdgeOverflow::RollPast`) builds the
    // older result on the wall continued
    let f = "round_past_its_wall_on_the_continued_wall.rs";
    let quarter = |u: f64, r: f64| (u * (r * r - u * u).sqrt() + r * r * (u / r).asin()) / 2.0;
    let rolling = || BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    for r in [20.0, 50.0, 90.0] {
        case(
            cs,
            format!(
                "{f}::a_round_up_to_the_bound_is_tangent_to_the_top_and_keeps_the_bottom_edge#r{r}"
            ),
            move || {
                go(|| {
                    let t = 10.0;
                    let b = bx([0.0; 3], [100.0, 100.0, t]);
                    let e = edge_at(&b, [0.0, 50.0, t])?;
                    let xc = (r * r - (r - t) * (r - t)).sqrt();
                    let want = 100.0 * t * 100.0 - 100.0 * (xc * r - quarter(xc, r));
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::the_disc_round_keeps_its_bottom_rim"),
        move || {
            go(|| {
                let (big, t, r) = (13.0_f64, 2.0_f64, 2.5_f64);
                let xc = (r * r - (r - t) * (r - t)).sqrt();
                let lost = (big - xc) * (r * xc - quarter(xc, r))
                    + r * xc * xc / 2.0
                    + ((r - t) * (r - t) * (r - t) - r * r * r) / 3.0;
                let want = PI * big * big * t - 2.0 * PI * lost;
                let b = cyl([0.0; 3], big, t);
                let e = edge_at(&b, [0.0, big, t])?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    for r in [20.0, 50.0, 90.0] {
        case(
            cs,
            format!("{f}::rolling_past_the_plate_round_is_on_the_continued_wall#r{r}"),
            move || {
                go(|| {
                    let t = 10.0;
                    let b = bx([0.0; 3], [100.0, 100.0, t]);
                    let e = edge_at(&b, [0.0, 50.0, t])?;
                    let xm = r - (r * r - (r - t) * (r - t)).sqrt();
                    let lost = t * xm + r * (r - xm) - quarter(r - xm, r);
                    let want = 100.0 * t * 100.0 - 100.0 * lost;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &rolling(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::rolling_past_the_disc_round_is_on_the_continued_wall"),
        move || {
            go(|| {
                let (big, t, r) = (13.0_f64, 2.0_f64, 2.5_f64);
                let s = 3.125 * PI / 2.0 - (0.5 * 6.0_f64.sqrt() / 2.0 + 3.125 * 0.2_f64.asin());
                let removed = PI * (58.75 * 2.0 - 21.0 * s - (12.5 - (15.625 - 0.125) / 3.0));
                let want = 338.0 * PI - removed;
                let b = cyl([0.0; 3], big, t);
                let e = edge_at(&b, [0.0, big, t])?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &rolling(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_round_taking_a_whole_end_face_is_a_hemisphere"),
        || {
            go(|| {
                let b = cyl([0.0; 3], 10.0, 30.0);
                let e = edge_at(&b, [0.0, 10.0, 30.0])?;
                let want = PI * 100.0 * 20.0 + 2.0 / 3.0 * PI * 1000.0;
                Ok(blend(
                    &b,
                    &[round(&[e], 10.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
}

/// The cases of `blend_chamfer_corner.rs` (the ops tests of the chamfer corner) on the box's
/// corner `(40, 30, 20)`.
fn chamfer_corner(cs: &mut Vec<Case>) {
    use scx_blend::ChamferCorner;
    let f = "blend_chamfer_corner.rs";
    let corner_edges = [[20.0, 30.0, 20.0], [40.0, 15.0, 20.0], [40.0, 30.0, 10.0]];
    let d: f64 = 2.0;
    let mitre = 45.0 * d * d - 3.0 * d * d * d / 4.0;
    let facet = mitre + d * d * d / 12.0;
    for (name, corner, removed) in [
        (
            "a_box_corner_s_three_chamfers_mitre_or_take_the_facet#default",
            ChamferCorner::default(),
            mitre,
        ),
        (
            "a_box_corner_s_three_chamfers_mitre_or_take_the_facet#mitre",
            ChamferCorner::Mitre,
            mitre,
        ),
        (
            "a_box_corner_s_three_chamfers_mitre_or_take_the_facet#facet",
            ChamferCorner::Facet,
            facet,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                let es = edges_at(&b, &corner_edges)?;
                let opts = BlendOptions {
                    chamfer_corner: corner,
                    ..BlendOptions::default()
                };
                Ok(blend(
                    &b,
                    &[chamfer(&es, d)],
                    &opts,
                    &Want::Volume(24000.0 - removed, 1e-9),
                ))
            })
        });
    }
    for (name, corner, removed) in [
        ("mitre", ChamferCorner::Mitre, 354.75),
        ("facet", ChamferCorner::Facet, 356.0),
    ] {
        case(
            cs,
            format!("{f}::a_box_corner_s_unequal_chamfers_mitre_or_take_the_facet#{name}"),
            move || {
                go(|| {
                    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                    let es = edges_at(&b, &corner_edges)?;
                    let asks: Vec<BlendAsk> = es
                        .iter()
                        .zip([2.0, 3.0, 4.0])
                        .map(|(e, d)| chamfer(&[*e], d))
                        .collect();
                    let opts = BlendOptions {
                        chamfer_corner: corner,
                        ..BlendOptions::default()
                    };
                    Ok(blend(
                        &b,
                        &asks,
                        &opts,
                        &Want::Volume(24000.0 - removed, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::a_box_corner_s_two_distance_chamfers_mitre"),
        move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                let es = edges_at(&b, &corner_edges)?;
                let mut asks = Vec::new();
                for e in es {
                    asks.push(chamfer_facing(
                        &b,
                        e,
                        2.0,
                        Second::Distance(3.0),
                        [0.0, 0.0, 1.0],
                    )?);
                }
                Ok(blend(
                    &b,
                    &asks,
                    &BlendOptions::default(),
                    &Want::Volume(24000.0 - 258.8, 1e-9),
                ))
            })
        },
    );
    for (name, corner) in [
        ("mitre", ChamferCorner::Mitre),
        ("facet", ChamferCorner::Facet),
    ] {
        case(
            cs,
            format!(
                "{f}::a_chamfer_as_wide_as_the_other_two_together_is_refused_with_its_fit#{name}"
            ),
            move || {
                go(|| {
                    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                    let es = edges_at(&b, &corner_edges)?;
                    let asks: Vec<BlendAsk> = es
                        .iter()
                        .zip([1.0, 2.0, 3.0])
                        .map(|(e, d)| chamfer(&[*e], d))
                        .collect();
                    let opts = BlendOptions {
                        chamfer_corner: corner,
                        ..BlendOptions::default()
                    };
                    Ok(blend(&b, &asks, &opts, &Want::Refusal))
                })
            },
        );
    }
}

/// `issue_2845_stepped_wall.rs` and `round_runs_out_past_its_side_edge.rs`.
fn walls(cs: &mut Vec<Case>) {
    let f = "issue_2845_stepped_wall.rs";
    let stepped = || {
        union(
            &bx([16.0, -20.0, -40.0], [4.0, 40.0, 42.0]),
            &bx([16.0, -20.0, -50.0], [7.0, 40.0, 10.0]),
        )
    };
    let (wall, ledge) = ([20.0, 20.0, -19.0], [23.0, 20.0, -45.0]);
    for r in [2.5, 3.0] {
        case(
            cs,
            format!("{f}::both_rounds_that_fit_build_their_closed_form#r{r}"),
            move || {
                go(|| {
                    let b = stepped();
                    let es = edges_at(&b, &[wall, ledge])?;
                    let want = 9520.0 - spandrel(r) * 52.0;
                    Ok(blend(
                        &b,
                        &[round(&es, r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }
    // since #30567 (row PF3892) the wall's round past its 4 mm keeps the back face's inner
    // edge; rolling past, it is trimmed at its crease with the wall's inner face
    for r in [4.5, 5.0, 6.0] {
        case(
            cs,
            format!("{f}::the_wall_alone_past_its_width_keeps_the_inner_edge#r{r}"),
            move || {
                go(|| {
                    let b = stepped();
                    let e = edge_at(&b, wall)?;
                    let under = |u: f64| {
                        u / 2.0 * (r * r - u * u).max(0.0).sqrt() + r * r / 2.0 * (u / r).asin()
                    };
                    let xc = (r * r - (r - 4.0) * (r - 4.0)).sqrt();
                    let want = 9520.0 - 42.0 * (r * xc - under(xc));
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }
    let rolling = || BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    for r in [4.5, 5.0, 6.0] {
        case(
            cs,
            format!(
                "{f}::rolling_past_the_wall_alone_past_its_width_is_trimmed_at_its_crease#r{r}"
            ),
            move || {
                go(|| {
                    let b = stepped();
                    let e = edge_at(&b, wall)?;
                    let under = |u: f64| {
                        u / 2.0 * (r * r - u * u).max(0.0).sqrt() + r * r / 2.0 * (u / r).asin()
                    };
                    let want = 9520.0 - 42.0 * (4.0 * r - (under(r) - under(r - 4.0)));
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &rolling(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }

    // round_runs_out_past_its_side_edge.rs: the upright runs on until it leaves the material
    let f = "round_runs_out_past_its_side_edge.rs";
    for r in [2.0, 1.0, 0.7, 0.65, 0.6, 0.55, 0.5, 0.48, 0.45, 0.42] {
        case(
            cs,
            format!("{f}::the_upright_round_runs_on_until_it_leaves_the_material#r{r}"),
            move || {
                go(|| {
                    let b0 = bx([0.0; 3], [60.0, 40.0, 20.0]);
                    let mut b = b0;
                    for (at, rr) in [([30.0, 40.0, 20.0], 5.0), ([60.0, 20.0, 20.0], 3.0)] {
                        let e = edge_at(&b, at)?;
                        b = match blend_body(&b, &[round(&[e], rr)], &BlendOptions::default()) {
                            Ok(n) => n,
                            Err(Ok(e)) => return Ok(landed(&e)),
                            Err(Err(o)) => return Err(o),
                        };
                    }
                    let v0 = scx_volume(&b)
                        .map_err(|e| Out::Differs(format!("volume? {e}").replace(' ', "_")))?;
                    let layer = |z: f64| {
                        let s = |h: f64, c: f64| (h * h - c * c).max(0.0).sqrt();
                        let x = if z <= 17.0 {
                            60.0
                        } else {
                            57.0 + s(3.0, z - 17.0)
                        };
                        let y = if z <= 15.0 {
                            40.0
                        } else {
                            35.0 + s(5.0, z - 15.0)
                        };
                        let (a, bb) = (x - (60.0 - r), y - (40.0 - r));
                        if a <= 0.0 || bb <= 0.0 || a * a + bb * bb <= r * r {
                            return 0.0;
                        }
                        let under = |t: f64| 0.5 * (t * s(r, t) + r * r * (t / r).min(1.0).asin());
                        let x0 = s(r, bb);
                        a * bb - (bb * x0.min(a) + (under(a) - under(x0)).max(0.0))
                    };
                    let n = 20_000;
                    let mut sum = 15.0 * layer(7.5);
                    for (lo, hi) in [(15.0, 17.0), (17.0, 20.0)] {
                        let h = (hi - lo) / f64::from(n);
                        let mut t = layer(lo) + layer(hi);
                        for i in 1..n {
                            t += f64::from(if i % 2 == 1 { 4 } else { 2 })
                                * layer(lo + f64::from(i) * h);
                        }
                        sum += t * h / 3.0;
                    }
                    let e = edge_at(&b, [60.0, 40.0, 8.0])?;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(v0 - sum, 1e-8),
                    ))
                })
            },
        );
    }
}

/// `blend_hollow.rs`: rounds that would open into the hollow behind a thin wall.
fn hollow(cs: &mut Vec<Case>) {
    let f = "blend_hollow.rs";
    let quarter = 1.0 - PI / 4.0;
    let thin = || {
        minus(
            &bx([-52.0, -32.0, 0.0], [104.0, 64.0, 42.0]),
            &bx([-50.0, -30.0, -1.0], [100.0, 60.0, 41.0]),
        )
    };
    let stepped = || {
        let part = minus(
            &bx([-52.0, -32.0, 0.0], [104.0, 64.0, 42.0]),
            &bx([-50.0, -30.0, -1.0], [98.6, 60.0, 41.0]),
        );
        minus(&part, &bx([48.6, -30.0, -1.0], [1.4, 60.5, 41.0]))
    };
    let blind = move || minus(&stepped(), &cyl([0.0, 20.0, 39.0], 1.0, 1.5));
    let u_shell = || {
        let b = minus(
            &bx([0.0; 3], [60.0, 20.0, 50.0]),
            &bx([3.0, -1.0, -1.0], [54.0, 22.0, 48.0]),
        );
        let es = edges_at(&b, &[[3.0, 10.0, 47.0], [57.0, 10.0, 47.0]])?;
        blend_body(&b, &[round(&es, 15.0)], &BlendOptions::default()).map_err(|e| match e {
            Ok(e) => landed(&e),
            Err(o) => o,
        })
    };
    let top = [0.0, 32.0, 42.0];
    let inside = [0.0, 30.0, 40.0];
    let id = format!("{f}::a_round_through_a_thin_wall_is_refused_as_breaking_through");
    case(cs, format!("{id}#r7"), move || {
        go(|| {
            let b = thin();
            let e = edge_at(&b, top)?;
            Ok(blend(
                &b,
                &[round(&[e], 7.0)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    for r in [5.0, 6.8] {
        case(cs, format!("{id}#r{r}"), move || {
            go(|| {
                let b = thin();
                let e = edge_at(&b, top)?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(39552.0 - quarter * r * r * 104.0, 1e-7),
                ))
            })
        });
    }
    case(cs, format!("{id}#top_and_inside_r5"), move || {
        go(|| {
            let b = thin();
            let es = edges_at(&b, &[top, inside])?;
            Ok(blend(
                &b,
                &[round(&es, 5.0)],
                &BlendOptions::default(),
                &Want::Volume(39552.0 - quarter * 25.0 * 4.0, 1e-7),
            ))
        })
    });
    let id = format!("{f}::a_round_past_an_inside_round_is_refused_as_breaking_through");
    let outer = [[0.0, 10.0, 50.0], [60.0, 10.0, 50.0]];
    case(cs, format!("{id}#r30"), move || {
        go(|| {
            let b = u_shell()?;
            let es = edges_at(&b, &outer)?;
            Ok(blend(
                &b,
                &[round(&es, 30.0)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    for r in [18.0, 25.0] {
        case(cs, format!("{id}#r{r}"), move || {
            go(|| {
                let b = u_shell()?;
                let es = edges_at(&b, &outer)?;
                let base = 60.0 * 20.0 * 50.0 - 54.0 * 20.0 * 47.0 + 2.0 * quarter * 225.0 * 20.0;
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(base - 2.0 * quarter * r * r * 20.0, 1e-7),
                ))
            })
        });
    }
    let id = format!("{f}::an_inside_round_holds_the_wall_an_outer_round_runs_over");
    for (name, sizes, want) in [
        ("r7_r7", [7.0, 7.0], 39_509.938_040_025_9),
        ("r13.8_r7", [13.8, 7.0], 36_353.196_528_043),
    ] {
        case(cs, format!("{id}#{name}"), move || {
            go(|| {
                let b = thin();
                let t = edge_at(&b, top)?;
                let i = edge_at(&b, inside)?;
                Ok(blend(
                    &b,
                    &[round(&[t], sizes[0]), round(&[i], sizes[1])],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-7),
                ))
            })
        });
    }
    case(
        cs,
        format!("{f}::a_concave_round_too_small_to_fill_is_no_fill#r8_r1"),
        move || {
            go(|| {
                let b = thin();
                let t = edge_at(&b, top)?;
                let i = edge_at(&b, inside)?;
                Ok(blend(
                    &b,
                    &[round(&[t], 8.0), round(&[i], 1.0)],
                    &BlendOptions::default(),
                    &Want::Refusal,
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::an_inside_round_meeting_another_round_is_no_fill"),
        move || {
            go(|| {
                let b = thin();
                let es = edges_at(&b, &[top, inside, [50.0, 0.0, 40.0]])?;
                // Judged by truth, not the pin's refusal (research 80 `BL40`): the top
                // round's arc lies in the concave rounds' material, which meet in a mitre
                // at the hollow's corner; the hollow box's 39552 plus the fillet section
                // `A` over the concave runs (100 + 60 less the mitre's centroid offset
                // `x r`, twice) less `A` over the top round's 104.
                let a = (1.0 - PI / 4.0) * 49.0;
                let pi = PI;
                let x = (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
                let v = 39552.0 + a * (160.0 - 14.0 * x - 104.0);
                Ok(blend(
                    &b,
                    &[round(&es, 7.0)],
                    &BlendOptions::default(),
                    &Want::Volume(v, 1e-9),
                ))
            })
        },
    );
    for (name, two) in [("with_the_inside_round", true), ("alone", false)] {
        case(
            cs,
            format!("{f}::a_hollow_running_on_past_the_inside_round_is_refused#{name}"),
            move || {
                go(|| {
                    let b = stepped();
                    let mut es = vec![edge_at(&b, top)?];
                    if two {
                        es.push(edge_at(&b, inside)?);
                    }
                    Ok(blend(
                        &b,
                        &[round(&es, 7.0)],
                        &BlendOptions::default(),
                        &Want::Refusal,
                    ))
                })
            },
        );
    }
    for (name, make) in [
        (
            "stepped",
            Box::new(stepped) as Box<dyn Fn() -> Brep + Send + Sync>,
        ),
        ("blind_hole", Box::new(blind)),
    ] {
        case(
            cs,
            format!("{f}::a_curved_face_clear_of_the_band_leaves_its_stretches_judged#{name}"),
            move || {
                go(|| {
                    let b = make();
                    let e = edge_at(&b, top)?;
                    Ok(blend(
                        &b,
                        &[round(&[e], 6.5)],
                        &BlendOptions::default(),
                        &Want::Refusal,
                    ))
                })
            },
        );
    }
}

/// The arm and boss of `tangent_rollover.rs`: a rectangle with a half disc on one side, swept 5.
fn arm_and_boss() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(
            p(-54.0, -90.0),
            p(-72.0, -90.0),
            p(-36.0, -90.0),
            Sense::Forward,
        ),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn boss_round_area(r: f64) -> f64 {
    let (bx, by, rb) = (-54.0, -90.0, 18.0);
    let cy = -65.0 - r;
    let cx = bx + ((rb + r).powi(2) - (cy - by).powi(2)).sqrt();
    let line = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |ox: f64, oy: f64, rad: f64, from: f64, to: f64| {
        0.5 * (rad * rad * (to - from) + ox * rad * (to.sin() - from.sin())
            - oy * rad * (to.cos() - from.cos()))
    };
    let toward_b = (by - cy).atan2(bx - cx);
    let from_b = toward_b - PI;
    let total = line((-36.0, -65.0), (cx, -65.0))
        + arc(cx, cy, r, PI / 2.0, toward_b)
        + arc(bx, by, rb, from_b, 0.0)
        + line((-36.0, -90.0), (-36.0, -65.0));
    total.abs()
}

fn boss_rounds(cs: &mut Vec<Case>) {
    let f = "tangent_rollover.rs::a_round_past_a_side_running_into_a_boss_rolls_onto_the_boss";
    for r in [26.0, 28.0, 30.0] {
        case(cs, format!("{f}#r{r}"), move || {
            go(|| {
                let b = arm_and_boss();
                let e = edge_at(&b, [-36.0, -65.0, 2.5])?;
                let profile = 72.0 * 25.0 + 36.0 * 25.0 + PI * 18.0 * 18.0 / 2.0;
                let want = 5.0 * (profile + boss_round_area(r));
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-6 / want),
                ))
            })
        });
    }
    for r in [38.0, 40.0] {
        case(cs, format!("{f}#r{r}_refused"), move || {
            go(|| {
                let b = arm_and_boss();
                let e = edge_at(&b, [-36.0, -65.0, 2.5])?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Refusal,
                ))
            })
        });
    }
}

/// `wr697_end_and_join.rs`: closed forms of ends and joins.
fn ends_and_joins(cs: &mut Vec<Case>) {
    let f = "wr697_end_and_join.rs";
    case(
        cs,
        format!("{f}::a_square_bar_rounded_on_its_four_long_edges_is_a_rod"),
        || {
            go(|| {
                let b = bx([0.0; 3], [20.0, 4.0, 4.0]);
                let es = edges_at(
                    &b,
                    &[
                        [10.0, 0.0, 0.0],
                        [10.0, 4.0, 0.0],
                        [10.0, 0.0, 4.0],
                        [10.0, 4.0, 4.0],
                    ],
                )?;
                Ok(blend(
                    &b,
                    &[round(&es, 2.0)],
                    &BlendOptions::default(),
                    &Want::Volume(80.0 * PI, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_mixed_convexity_end_on_a_sloped_wall_has_its_closed_form"),
        || {
            go(|| {
                // the upper block's profile in (x, z), swept along y: local y is -z
                let doc = Document::default();
                let pts = [(0.0, 10.0), (20.0, 10.0), (17.0, 20.0), (0.0, 20.0)];
                let p = |q: (f64, f64)| Point2::new(q.0, -q.1);
                let segs: Vec<Segment> = (0..4)
                    .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % 4])))
                    .collect();
                let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                let fr = Frame::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let upper = scx_make::extrude(
                    &region,
                    &fr,
                    Span::new(mm(0.0), mm(30.0)),
                    &mut PlainCx::new().cx(&doc),
                )
                .map_err(|e| Out::Unsupported(format!("extrude {e:?}").replace(' ', "_")))?
                .body;
                let b = union(&bx([0.0; 3], [40.0, 30.0, 10.0]), &upper);
                let e = edge_at(&b, [30.0, 0.0, 10.0])?;
                let want = 17550.0 - 78.0 + 19.4 * PI;
                Ok(blend(
                    &b,
                    &[round(&[e], 2.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_cut_ball_s_rim_joins_on_its_shared_sections"),
        || {
            go(|| {
                let ball = scx_make::sphere(
                    &Frame::WORLD,
                    mm(10.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .map_err(|e| Out::Unsupported(format!("sphere {e:?}").replace(' ', "_")))?
                .body;
                let b = minus(&ball, &bx([-20.0, -20.0, 4.0], [40.0, 40.0, 20.0]));
                let q = 42.0_f64.sqrt();
                let mut es = edges_at(&b, &[[q, q, 4.0], [-q, -q, 4.0]])?;
                es.dedup();
                Ok(blend(
                    &b,
                    &[round(&es, 2.0)],
                    &BlendOptions::default(),
                    &Want::Volume(3_261.518_762_521_006, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_tee_s_closed_saddle_is_a_closed_join"),
        || {
            go(|| {
                let doc = Document::default();
                let fr = Frame::new(
                    Point3::new(-50.0, 0.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                )
                .unwrap();
                let pipe =
                    scx_make::cylinder(&fr, mm(20.0), mm(100.0), &mut PlainCx::new().cx(&doc))
                        .map_err(|e| Out::Unsupported(format!("cylinder {e:?}").replace(' ', "_")))?
                        .body;
                let b = union(&pipe, &cyl([0.0; 3], 8.0, 40.0));
                let h = 0.5_f64.sqrt() * 8.0;
                let e = edge_at(&b, [h, h, 368.0_f64.sqrt()])?;
                let want = 129_829.952_905_668_95;
                Ok(blend(
                    &b,
                    &[round(&[e], 3.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 5e-3 / want),
                ))
            })
        },
    );
}

/// `issue_3045_round_at_plate_arc_end.rs`: a round on the edge where a plate's straight side
/// meets its arc end, removing the area between the corner, the side, the arc and the round.
fn plate_arc_end(cs: &mut Vec<Case>) {
    let f = "issue_3045_round_at_plate_arc_end.rs";
    case(
        cs,
        format!("{f}::the_round_builds_for_every_radius#straight_end"),
        || {
            go(|| {
                let b = bx([0.0; 3], [100.0, 30.0, 8.0]);
                let e = edge_at(&b, [100.0, 0.0, 4.0])?;
                let want = 8.0 * (3000.0 - spandrel(10.0));
                Ok(blend(
                    &b,
                    &[round(&[e], 10.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    let rows: Vec<(f64, f64)> = [3.0, 6.0, 6.25, 6.3, 6.5, 7.0, 10.0, 11.8, 11.9, 12.0]
        .iter()
        .map(|&r| (1.0, r))
        .chain([6.0, 12.5, 13.0, 20.0].iter().map(|&r| (2.0, r)))
        .collect();
    for (sc, r) in rows {
        case(
            cs,
            format!("{f}::the_round_builds_for_every_radius#scale{sc}_r{r}"),
            move || {
                go(|| {
                    let (cx, cy, rc, t) = (93.75 * sc, 15.0 * sc, 16.25 * sc, 8.0 * sc);
                    let doc = Document::default();
                    let p = |x: f64, y: f64| Point2::new(x, y);
                    let segs = vec![
                        Segment::line(p(0.0, 0.0), p(100.0 * sc, 0.0)),
                        Segment::arc(
                            p(cx, cy),
                            p(100.0 * sc, 0.0),
                            p(100.0 * sc, 30.0 * sc),
                            Sense::Forward,
                        ),
                        Segment::line(p(100.0 * sc, 30.0 * sc), p(0.0, 30.0 * sc)),
                        Segment::line(p(0.0, 30.0 * sc), p(0.0, 0.0)),
                    ];
                    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                    let b = scx_make::extrude(
                        &region,
                        &Frame::WORLD,
                        Span::new(mm(0.0), mm(t)),
                        &mut PlainCx::new().cx(&doc),
                    )
                    .map_err(|e| Out::Unsupported(format!("extrude {e:?}").replace(' ', "_")))?
                    .body;
                    let e = edge_at(&b, [100.0 * sc, 0.0, t / 2.0])?;
                    let turn = 2.0 * (cy / rc).asin();
                    let volume = t * (3000.0 * sc * sc + rc * rc / 2.0 * (turn - turn.sin()));
                    let fx = cx + ((rc - r).powi(2) - (cy - r).powi(2)).sqrt();
                    let contact = (r - cy).atan2(fx - cx);
                    let corner = (-cy).atan2(100.0 * sc - cx);
                    let arc = |(ox, oy): (f64, f64), rad: f64, a: f64, b: f64| {
                        0.5 * (rad * rad * (b - a)
                            + ox * rad * (b.sin() - a.sin())
                            + oy * rad * (a.cos() - b.cos()))
                    };
                    let removed = (arc((fx, r), r, -PI / 2.0, contact)
                        + arc((cx, cy), rc, contact, corner))
                    .abs();
                    let want = volume - t * removed;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-6 / want),
                    ))
                })
            },
        );
    }
}

// ---------------------------------------------------------------------------------------
// The fin on the tube (`tangent_rollover.rs`, #19476 and #19505)

/// The tube's radius, the Root rounds' radius, the fin's thickness and the height of its top.
const TUBE: f64 = 10.0;
const ROOT: f64 = 1.0;
const FIN: f64 = 0.62;
const FIN_TOP: f64 = 55.0;

/// #19476's part with its fin at `y0`: a tube of radius [`TUBE`] and height 75 about z (its
/// seam the ruling x = 10, y = 0) with a fin 6 long, [`FIN`] thick and [`FIN_TOP`] high on it
/// at x = 9..15, its sides the planes y = `y0` and y = `y0` + [`FIN`], the fin's root rounded
/// [`ROOT`] on both sides.
fn tube_with_fin(y0: f64) -> Result<Brep, Out> {
    let b = union(
        &cyl([0.0; 3], TUBE, 75.0),
        &bx([9.0, y0, 0.0], [6.0, FIN, FIN_TOP]),
    );
    let on_tube = |y: f64| [(TUBE * TUBE - y * y).sqrt(), y, 30.0];
    let roots = edges_at(&b, &[on_tube(y0 + FIN), on_tube(y0)])?;
    blend_body(&b, &[round(&roots, ROOT)], &BlendOptions::default()).map_err(|e| match e {
        Ok(e) => landed(&e),
        Err(o) => o,
    })
}

/// One side of the fin (the plane y = `y`, its Root round's axis at y = `yc`): W, where the
/// Root round's top arc meets the side's top edge; V, where that arc meets the tube; and W's
/// distance from the tube's axis.
fn fin_side(y: f64, yc: f64) -> ([f64; 2], [f64; 2], f64) {
    let d = TUBE + ROOT;
    let cx = (d * d - yc * yc).sqrt();
    ([cx, y], [TUBE / d * cx, TUBE / d * yc], cx.hypot(y))
}

/// The volume the fin top's round `r` adds: the torus the ball sweeps about the tube's axis
/// (its centre [`TUBE`] + r from the axis, r above the fin's top) over the fin top's face, cut
/// flush with the fin's sides and the Root rounds continued upward. At distance p from the
/// axis the torus stands r - sqrt(r^2 - (TUBE + r - p)^2) above the top, and the face spans
/// the angle from one side to the other: on each side the Root round's arc up to W, then the
/// side's line. With p = TUBE + r - r sin(phi) the integrand is smooth; Simpson's rule between
/// the values of phi where a side's boundary passes W.
fn fin_top_round_volume(y0: f64, r: f64) -> f64 {
    let y1 = y0 + FIN;
    let d = TUBE + ROOT;
    let (_, _, wp) = fin_side(y1, y1 + ROOT);
    let (_, _, wm) = fin_side(y0, y0 - ROOT);
    let centre = |yc: f64| yc.atan2((d * d - yc * yc).sqrt());
    let (ap, am) = (centre(y1 + ROOT), centre(y0 - ROOT));
    let span = |p: f64| {
        let delta = ((p * p + d * d - ROOT * ROOT) / (2.0 * d * p))
            .min(1.0)
            .acos();
        let hi = if p < wp { ap - delta } else { (y1 / p).asin() };
        let lo = if p < wm { am + delta } else { (y0 / p).asin() };
        hi - lo
    };
    let f = |phi: f64| {
        let p = TUBE + r - r * phi.sin();
        r * (1.0 - phi.cos()) * p * span(p) * r * phi.cos()
    };
    let mut cuts = vec![0.0, PI / 2.0];
    for w in [wp, wm] {
        let s = (TUBE + r - w) / r;
        if s > 0.0 && s < 1.0 {
            cuts.push(s.asin());
        }
    }
    cuts.sort_by(f64::total_cmp);
    let simpson = |a: f64, b: f64| {
        let n = 4000;
        let h = (b - a) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (f(a) + f(b) + inner) * h / 3.0
    };
    cuts.windows(2).map(|w| simpson(w[0], w[1])).sum()
}

/// The fin top's round `r` on [`tube_with_fin`]`(y0)`, asked on the fin top's edge against the
/// tube, judged against the input's volume plus [`fin_top_round_volume`].
fn fin_top_round(y0: f64, r: f64) -> Out {
    go(|| {
        let b = tube_with_fin(y0)?;
        let y = y0 + 0.2;
        let e = edge_at(&b, [(TUBE * TUBE - y * y).sqrt(), y, FIN_TOP])?;
        let before = scx_volume(&b).map_err(|e| Out::Differs(format!("input_volume? {e}")))?;
        let v = before + fin_top_round_volume(y0, r);
        let want = Want::Volume(v, 1e-6 / v);
        Ok(blend(
            &b,
            &[round(&[e], r)],
            &BlendOptions::default(),
            &want,
        ))
    })
}

/// The `a_fin_top_*` tests of `tangent_rollover.rs`: the corner Roll-over's concave chain asked
/// on its own (#19476), and its seam turn where the tube's seam lies in a fin side (#19505).
fn fin_on_tube(cs: &mut Vec<Case>) {
    let f = "tangent_rollover.rs";
    let stays = "a_fin_top_round_that_stays_on_the_root_rounds_adds_the_closed_form";
    for (y0, r) in [(-0.62, 0.5), (-0.62, 0.85), (-0.31, 0.85)] {
        case(cs, format!("{f}::{stays}#{y0}_{r}"), move || {
            fin_top_round(y0, r)
        });
    }
    for (name, y0) in [
        (
            "a_fin_top_round_past_the_fin_s_sides_rolls_over_the_root_rounds",
            -0.31,
        ),
        (
            "a_fin_top_round_on_a_tube_with_its_seam_elsewhere_rolls_over_the_root_rounds",
            2.0,
        ),
        (
            "a_fin_top_round_whose_seam_lies_in_the_fin_s_side_rolls_over_the_root_rounds",
            -0.62,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || fin_top_round(y0, 1.0));
    }
    // the pin refuses 0.93 by its tube's seam vertex, which scx's tube has not: judged against
    // the closed form (bug:fin-top-round-refused-at-seam-section, row PF1054)
    case(
        cs,
        format!("{f}::a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93"),
        || fin_top_round(-0.62, 0.93),
    );
}

/// `blend.fillet_executive_p3`'s six `box_diff_cyl` goldens rows (#18640): a 10 mm cube about
/// the origin less a 2.5 mm cylinder along x on the top face's centre line, 5 mm long, every
/// edge rounded. The opening's four corners are mixed (two convex edges, one concave), where
/// the pin builds its WR-613 face-sided corner patch. No closed form holds for those corners,
/// so each row is judged against the pin's volume at its mass record's accuracy (1e-4). The
/// `curve-sih` rows set the pin's curve-blend smoothing step, which scx has no ask for, so
/// `r0.1`, `step2` and `source-file` ask the same round here.
fn box_diff_cyl(cs: &mut Vec<Case>) {
    let id = "blend_fillet_executive_p3::box_diff_cyl_all_edges";
    for (row, r, v) in [
        ("curve-sih-r0.1", 0.1, 950.647_934_614_294_3),
        ("curve-sih-r0.25", 0.25, 949.276_353_552_611_3),
        ("curve-sih-r0.5", 0.5, 944.477_109_231_439),
        ("curve-sih-r1.0", 1.0, 925.949_013_406_605_9),
        ("curve-sih-step2", 0.1, 950.647_934_614_294_3),
        ("source-file", 0.1, 950.648_098_797_075_1),
    ] {
        case(cs, format!("{id}#{row}"), move || {
            go(|| {
                let pocket = scx_make::cylinder(
                    &Frame::new(
                        Point3::new(-2.5, 5.0, 0.0),
                        Vec3::new(1.0, 0.0, 0.0),
                        Vec3::new(0.0, 1.0, 0.0),
                    )
                    .unwrap(),
                    mm(2.5),
                    mm(5.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .body;
                let b = minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &pocket);
                let all: Vec<_> = b.edges().map(|e| e.id()).collect();
                Ok(blend(
                    &b,
                    &[round(&all, r)],
                    &BlendOptions::default(),
                    &Want::Volume(v, 1e-4),
                ))
            })
        });
    }
}

/// #24283's `17346` corpus cases (the pin records their blends' operands as built steps, so
/// `t_fillets` cannot replay them): a round larger than the corner cylinder it runs past, built
/// here from scx's own block and boolean, judged against the volume of the corner's own ball rolled
/// on along the crease of the larger rounds (`scx_testkit::tight_corner`). The pin's patch there is
/// no ball's (row `PF7558`, bug:pin-tight-corner-not-a-ball): 14139.952832593 and 14204.941040741
/// for the pocket, 15341.179788058 for the box.
fn tight_corners(cs: &mut Vec<Case>) {
    use scx_testkit::tight_corner::holds;
    let f = "fillets/17346";
    let square = std::f64::consts::FRAC_PI_2;
    let spandrel = |r: f64| (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
    // the 40 x 20 x 20 block with the 20 x 10 x 10 pocket open at its front and top, its two
    // vertical corners rounded 2, then the floor's tangent chain rounded `big`
    for big in [4.0, 5.0] {
        let along = (40.0 - 4.0 * big) * spandrel(big);
        let v = 14_000.0 + 20.0 * spandrel(2.0) + along + 2.0 * holds(big, 2.0, square);
        case(
            cs,
            format!("{f}-pocket-floor-round-r{big}-over-r2-corners"),
            move || {
                go(|| {
                    let b = minus(
                        &bx([0.0; 3], [40.0, 20.0, 20.0]),
                        &bx([10.0, -1.0, 10.0], [20.0, 11.0, 11.0]),
                    );
                    let d = 1.0 / 2f64.sqrt();
                    let arc =
                        |x: f64, s: f64| [x + s * 2.0 * (1.0 - d), 10.0 - 2.0 * (1.0 - d), 10.0];
                    Ok(steps(
                        &b,
                        &[
                            Step::Round(vec![[10.0, 10.0, 15.0], [30.0, 10.0, 15.0]], 2.0),
                            Step::RoundNear(
                                vec![
                                    [20.0, 10.0, 10.0],
                                    [30.0, 4.0, 10.0],
                                    arc(30.0, -1.0),
                                    arc(10.0, 1.0),
                                    [10.0, 4.0, 10.0],
                                ],
                                big,
                            ),
                        ],
                        &Want::Volume(v, 1e-9),
                    ))
                })
            },
        );
    }
    // its convex dual: the block's four vertical edges rounded 2, then its whole top loop 5
    let takes = 80.0 * spandrel(2.0) + 80.0 * spandrel(5.0) + 4.0 * holds(5.0, 2.0, square);
    case(
        cs,
        format!("{f}-convex-box-top-round-r5-over-r2-corners"),
        move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 20.0, 20.0]);
                let c = 2.0 * (1.0 - 1.0 / 2f64.sqrt());
                Ok(steps(
                    &b,
                    &[
                        Step::Round(
                            vec![
                                [40.0, 20.0, 10.0],
                                [0.0, 20.0, 10.0],
                                [0.0, 0.0, 10.0],
                                [40.0, 0.0, 10.0],
                            ],
                            2.0,
                        ),
                        Step::RoundNear(
                            vec![
                                [0.0, 10.0, 20.0],
                                [c, c, 20.0],
                                [20.0, 0.0, 20.0],
                                [40.0 - c, c, 20.0],
                                [40.0, 10.0, 20.0],
                                [40.0 - c, 20.0 - c, 20.0],
                                [20.0, 20.0, 20.0],
                                [c, 20.0 - c, 20.0],
                            ],
                            5.0,
                        ),
                    ],
                    &Want::Volume(16_000.0 - takes, 1e-9),
                ))
            })
        },
    );
}

/// #24585's design (`fuzz_seed_73_boolean_join`, step 6): the prism of a 45 x 25 rectangle and
/// the arc through (-10, 12.5) on its side x = 0, 27.5 tall; its back face meets the arc at a
/// shallow kink (12.7 degrees). The arc side's back edge and the back face's foot are rounded
/// 3, the two rounds meeting at the corner (0, 25, 0) with the arc's foot sharp. Truth: the
/// prism less the union of the two rounds' cut-offs, slice by slice a closed form in
/// circle-segment primitives (the foot round's strip above y = 22 + sqrt(9 - (3 - z)^2) running
/// on to the arc, and the kink round's circle about (0.3558, 22) beyond the mitre
/// x = z - 3 + 0.3558), integrated over z by Gauss-Legendre in z = 3 - 3 cos t, split where the
/// mitre leaves the kink round (100 and 200 nodes agree to the last digit). The foot round's cut
/// on the arc is marched (Sampled), 8e-10 off.
const SEED_73_FILLET: f64 = 35_972.084_978_098_23;

fn shallow_kink_corner(cs: &mut Vec<Case>) {
    case(
        cs,
        "boolean_regression_tests.rs::fuzz_seed_73_boolean_join_builds#fillet",
        || {
            go(|| {
                let doc = Document::default();
                let p = |x: f64, y: f64| Point2::new(x, y);
                let segs = vec![
                    Segment::line(p(0.0, 0.0), p(45.0, 0.0)),
                    Segment::line(p(45.0, 0.0), p(45.0, 25.0)),
                    Segment::line(p(45.0, 25.0), p(0.0, 25.0)),
                    Segment::arc(p(2.8125, 12.5), p(0.0, 25.0), p(0.0, 0.0), Sense::Forward),
                ];
                let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                let b = scx_make::extrude(
                    &region,
                    &Frame::WORLD,
                    Span::new(mm(0.0), mm(27.5)),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap()
                .body;
                let es = edges_at(&b, &[[0.0, 25.0, 13.75], [22.5, 25.0, 0.0]])?;
                Ok(blend(
                    &b,
                    &[round(&es, 3.0)],
                    &BlendOptions::default(),
                    &Want::Volume(SEED_73_FILLET, 1e-9),
                ))
            })
        },
    );
}

// ---------------------------------------------------------------------------------------
// The lobed disc (`blend.rs`, #23675): a round whose rail never reaches the side edge that
// dips beside it

/// The lobe arcs' radius.
const LOBE_R: f64 = 7.0;

/// The 12-lobed disc's lobe `i`: the centre of its tip arc (radius [`LOBE_R`], 48 from the
/// axis) and the arc's start and end angles about it (110 degrees).
fn lobe(i: usize) -> ([f64; 2], f64, f64) {
    let theta_mid = (i as f64 + 0.5) * std::f64::consts::TAU / 12.0;
    let c = [48.0 * theta_mid.cos(), 48.0 * theta_mid.sin()];
    let half = 55.0_f64.to_radians();
    (c, theta_mid - half, theta_mid + half)
}

/// The cubic Bezier from valley `i` (40 from the axis) to lobe `i`'s start: its control points
/// sit 43 and `bulge` from the axis, 4 and 7 degrees from the valley.
fn spline_before_lobe(i: usize, bulge: f64) -> [[f64; 2]; 4] {
    let theta_i = i as f64 * std::f64::consts::TAU / 12.0;
    let pt = |r: f64, a: f64| [r * a.cos(), r * a.sin()];
    let (c, start, _) = lobe(i);
    [
        pt(40.0, theta_i),
        pt(43.0, theta_i + 4.0_f64.to_radians()),
        pt(bulge, theta_i + 7.0_f64.to_radians()),
        [c[0] + LOBE_R * start.cos(), c[1] + LOBE_R * start.sin()],
    ]
}

/// The pin's 12-lobed disc, `height` thick: lobe tip arcs joined by cubic splines through the
/// valleys (each lobe's second spline the first's mirror image about the lobe's middle). At
/// `bulge` 47 the spline dips inside its lobe's circle by more than half a millimetre before
/// the lobe, at 49 by less (0.37 at the nearest), at 50 it leaves the arc tangentially within
/// the kernel's tolerance.
fn lobed_disc(height: f64, bulge: f64) -> Result<Brep, Out> {
    let doc = Document::default();
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let mut segs = Vec::new();
    for i in 0..12 {
        let (c, start, end) = lobe(i);
        let before = spline_before_lobe(i, bulge);
        segs.push(Segment::cubic(
            p(before[0]),
            p(before[1]),
            p(before[2]),
            p(before[3]),
        ));
        segs.push(Segment::arc(
            p(c),
            p([c[0] + LOBE_R * start.cos(), c[1] + LOBE_R * start.sin()]),
            p([c[0] + LOBE_R * end.cos(), c[1] + LOBE_R * end.sin()]),
            Sense::Forward,
        ));
        let theta_mid = (i as f64 + 0.5) * std::f64::consts::TAU / 12.0;
        let mirror = |q: [f64; 2]| {
            let (cs, sn) = ((2.0 * theta_mid).cos(), (2.0 * theta_mid).sin());
            [cs * q[0] + sn * q[1], sn * q[0] - cs * q[1]]
        };
        segs.push(Segment::cubic(
            p(mirror(before[3])),
            p(mirror(before[2])),
            p(mirror(before[1])),
            p(mirror(before[0])),
        ));
    }
    let region = Region::new(segs, vec![], doc.resolution())
        .map_err(|e| Out::Unsupported(format!("region {e:?}").replace(' ', "_")))?;
    Ok(scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(height)),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| Out::Unsupported(format!("extrude {e:?}").replace(' ', "_")))?
    .body)
}

/// The pin's closed form of the volume a round of radius `r` on lobe 0's arc takes off past
/// one of its vertices, by Pappus about the lobe's axis: at each station past the vertex the
/// section between the rail on the top face (`R - r` from the axis) and the spline's edge
/// (`rho` from the axis), above the torus, with first moment
/// `m(rho) = ∫_{R-r}^{rho} x (r - sqrt(r^2 - (x - R + r)^2)) dx` in closed form, integrated over
/// the spline's angle from the vertex back to where the spline reaches the rail or, where it
/// never does, to its nearest approach (the capped End). Returns the volume and whether the
/// spline reaches the rail.
fn run_on_past_vertex(bulge: f64, r: f64) -> (f64, bool) {
    let a = LOBE_R - r;
    let moment = |rho: f64| {
        let u = (rho - a).clamp(0.0, r);
        let q = (r * r - u * u).max(0.0).sqrt();
        r * (u * u / 2.0 + a * u) + q.powi(3) / 3.0
            - r.powi(3) / 3.0
            - a * ((u / 2.0) * q + (r * r / 2.0) * (u / r).clamp(-1.0, 1.0).asin())
    };
    let (c, _, _) = lobe(0);
    let p = spline_before_lobe(0, bulge);
    let at = |t: f64| {
        let b = [
            (1.0 - t).powi(3),
            3.0 * t * (1.0 - t).powi(2),
            3.0 * t * t * (1.0 - t),
            t.powi(3),
        ];
        let x = (0..4).map(|k| b[k] * p[k][0]).sum::<f64>() - c[0];
        let y = (0..4).map(|k| b[k] * p[k][1]).sum::<f64>() - c[1];
        (x.hypot(y), y.atan2(x))
    };
    let n: i32 = 200_000;
    let mut volume = 0.0;
    let mut prev = at(1.0);
    let mut t_prev = 1.0;
    for i in 1..=n {
        let t = 1.0 - f64::from(i) / f64::from(n);
        let (rho, phi) = at(t);
        if rho < a {
            let f = (prev.0 - a) / (prev.0 - rho);
            let phi_x = prev.1 + f * (phi - prev.1);
            volume += 0.5 * (moment(prev.0) + moment(a)) * (phi_x - prev.1).abs();
            return (volume, true);
        }
        if rho > prev.0 && i > 1 {
            let (mut lo, mut hi) = (t, t_prev + (t_prev - t));
            let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..200 {
                let c1 = hi - gold * (hi - lo);
                let c2 = lo + gold * (hi - lo);
                if at(c1).0 < at(c2).0 {
                    hi = c2;
                } else {
                    lo = c1;
                }
            }
            // the last step may have passed the dip (rho is flat there): the piece back to it
            // is taken off, not added, so it keeps the run's sense of turn
            let dip = at(0.5 * (lo + hi));
            let sense = (prev.1 - at(1.0).1).signum();
            volume += 0.5 * (moment(prev.0) + moment(dip.0)) * (dip.1 - prev.1) * sense;
            return (volume, false);
        }
        volume += 0.5 * (moment(prev.0) + moment(rho)) * (phi - prev.1).abs();
        prev = (rho, phi);
        t_prev = t;
    }
    (volume, false)
}

/// The run-on reference bounded (row PF1367): `run_on_past_vertex`'s trapezoid, against the
/// same integral `∫ m(rho(t)) |dphi/dt| dt` by 20-point Gauss-Legendre over 2000 pieces in
/// `s` (`t = 1 - s^2`, the moment's square root at the vertex made smooth), out to the
/// crossing (`rho = R - r`) or the nearest approach (`drho/dt = 0`), each found by bisection.
/// They agree to 1e-9 on every bulge the closed forms read, inside the 1e-8 volume bound
/// (row PF1562), so a gap past that bound is the blend's, not the reference's.
#[test]
fn the_lobe_run_on_reference_agrees_with_a_gauss_legendre_integral() {
    let r = 0.5;
    let a = LOBE_R - r;
    let moment = |rho: f64| {
        let u = (rho - a).clamp(0.0, r);
        let q = (r * r - u * u).max(0.0).sqrt();
        r * (u * u / 2.0 + a * u) + q.powi(3) / 3.0
            - r.powi(3) / 3.0
            - a * ((u / 2.0) * q + (r * r / 2.0) * (u / r).clamp(-1.0, 1.0).asin())
    };
    // 20-point Gauss-Legendre nodes and weights, by Newton on P_20
    let n: u32 = 20;
    let mut nodes = Vec::with_capacity(20);
    for k in 1..=n {
        let mut x = (PI * (f64::from(k) - 0.25) / (f64::from(n) + 0.5)).cos();
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for j in 2..=n {
                let jf = f64::from(j);
                (p0, p1) = (p1, ((2.0 * jf - 1.0) * x * p1 - (jf - 1.0) * p0) / jf);
            }
            dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        nodes.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    let (c, _, _) = lobe(0);
    for bulge in [
        47.0, 48.0, 48.05, 48.1, 48.11, 48.2, 48.3, 48.5, 49.0, 49.5, 49.55, 49.75, 49.9,
    ] {
        let p = spline_before_lobe(0, bulge);
        // (rho, drho/dt, dphi/dt) at t
        let at = |t: f64| {
            let b = [
                (1.0 - t).powi(3),
                3.0 * t * (1.0 - t).powi(2),
                3.0 * t * t * (1.0 - t),
                t.powi(3),
            ];
            let d = [
                -3.0 * (1.0 - t).powi(2),
                3.0 * (1.0 - t).powi(2) - 6.0 * t * (1.0 - t),
                6.0 * t * (1.0 - t) - 3.0 * t * t,
                3.0 * t * t,
            ];
            let x = (0..4).map(|k| b[k] * p[k][0]).sum::<f64>() - c[0];
            let y = (0..4).map(|k| b[k] * p[k][1]).sum::<f64>() - c[1];
            let dx = (0..4).map(|k| d[k] * p[k][0]).sum::<f64>();
            let dy = (0..4).map(|k| d[k] * p[k][1]).sum::<f64>();
            let rho = x.hypot(y);
            (
                rho,
                (x * dx + y * dy) / rho,
                (x * dy - y * dx) / (rho * rho),
            )
        };
        let steps = 100_000;
        let h = 1.0 / f64::from(steps);
        let mut end = None;
        for i in 2..=steps {
            let t = 1.0 - f64::from(i) * h;
            let (rho, drho, _) = at(t);
            let crossed = rho < a;
            if crossed || drho < 0.0 {
                let (mut lo, mut hi) = (t, t + h);
                for _ in 0..200 {
                    let m = 0.5 * (lo + hi);
                    let (rm, dm, _) = at(m);
                    if (crossed && rm < a) || (!crossed && dm < 0.0) {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                end = Some((0.5 * (lo + hi), crossed));
                break;
            }
        }
        let (t_end, crossed) = end.expect("the spline turns back or reaches the rail");
        let f = |s: f64| {
            let (rho, _, dphi) = at(1.0 - s * s);
            moment(rho) * dphi.abs() * 2.0 * s
        };
        let s_end = (1.0 - t_end).sqrt();
        let pieces = 2000;
        let mut gl = 0.0;
        for k in 0..pieces {
            let (lo, hi) = (
                s_end * f64::from(k) / f64::from(pieces),
                s_end * f64::from(k + 1) / f64::from(pieces),
            );
            let (m, w) = (0.5 * (lo + hi), 0.5 * (hi - lo));
            gl += nodes.iter().map(|&(x, wt)| wt * f(m + w * x)).sum::<f64>() * w;
        }
        let (reference, crosses) = run_on_past_vertex(bulge, r);
        assert_eq!(crosses, crossed, "bulge {bulge}");
        assert!(
            (reference - gl).abs() < 1e-9,
            "bulge {bulge}: reference {reference}, Gauss-Legendre {gl}"
        );
    }
}

/// The volume a round of radius `r` on a lobe arc takes off between its two vertices: the
/// section between the rails less the quarter disc, swept over the arc's 110 degrees (Pappus).
fn capped_round(r: f64) -> f64 {
    let rho = LOBE_R;
    (r * r * (rho - r / 2.0) - (PI * r * r / 4.0) * (rho - r + 4.0 * r / (3.0 * PI)))
        * 110.0_f64.to_radians()
}

/// Rounds lobe 0's top arc edge of the disc at `bulge` with radius 0.5. With `removed`
/// `Some((off, tol))` the round must take `off` off the disc's own volume within `tol` (the
/// pin's test measures what the round removes); with `None` it must refuse.
fn round_lobe(bulge: f64, removed: Option<(f64, f64)>) -> Out {
    go(|| {
        let height = 10.0;
        let theta_mid = 15.0_f64.to_radians();
        let b = lobed_disc(height, bulge)?;
        let e = edge_at(&b, [55.0 * theta_mid.cos(), 55.0 * theta_mid.sin(), height])?;
        let want = match removed {
            Some((off, tol)) => {
                let before = scx_volume(&b).map_err(|e| Out::Unsupported(e.replace(' ', "_")))?;
                Want::Volume(before - off, tol / (before - off))
            }
            None => Want::Refusal,
        };
        Ok(blend(
            &b,
            &[round(&[e], 0.5)],
            &BlendOptions::default(),
            &want,
        ))
    })
}

fn lobed_discs(cs: &mut Vec<Case>) {
    let r = 0.5;
    // mm3 off the closed form: 1e-7 for the sampled rail of a Sample run (at most 3.3e-8 off, at
    // bulge 49.5), 1e-8 for the certified one. The pin's own test allows 1e-6
    let tol = if matches!(crate::proofs::proofs(), scx_brep::op::Proofs::Sample) {
        1e-7
    } else {
        1e-8
    };
    let built =
        move |bulge: f64| Some((capped_round(r) + 2.0 * run_on_past_vertex(bulge, r).0, tol));
    let f = "blend.rs::a_round_whose_rail_never_reaches_the_dipping_side_edge_is_capped_past_the_vertex";
    for bulge in [47.0, 49.0] {
        case(cs, format!("{f}#bulge{bulge}"), move || {
            round_lobe(bulge, built(bulge))
        });
    }
    case(cs, format!("{f}#bulge50_smooth"), move || {
        round_lobe(50.0, Some((capped_round(r), 1e-7)))
    });
    let f = "blend.rs::the_volume_is_continuous_where_the_side_edge_stops_reaching_the_rail";
    for bulge in [48.0, 48.05, 48.1, 48.11, 48.2, 48.3, 48.5, 49.5] {
        case(cs, format!("{f}#bulge{bulge}"), move || {
            round_lobe(bulge, built(bulge))
        });
    }
    case(cs, format!("{f}#bulge48.13"), || round_lobe(48.13, None));
}

/// The pin's other asserts on the lobed disc (#23675): the round adds one face where its rail
/// crosses the dipping spline's edge (bulge 47), three where it is capped past each vertex
/// (49) or at the smooth vertex (50); in the band where the cap would have no thickness
/// (48.13) it is refused as too large, naming a radius just below the round's.
#[test]
fn the_lobed_disc_adds_its_caps_and_names_its_fit_where_the_cap_grazes() {
    let r = 0.5;
    let theta_mid = 15.0_f64.to_radians();
    let at = [55.0 * theta_mid.cos(), 55.0 * theta_mid.sin(), 10.0];
    for (bulge, crosses, added) in [(47.0, true, 1), (49.0, false, 3), (50.0, false, 3)] {
        let b = lobed_disc(10.0, bulge).ok().unwrap();
        let e = edge_at(&b, at).ok().unwrap();
        if bulge < 50.0 {
            assert_eq!(run_on_past_vertex(bulge, r).1, crosses, "bulge {bulge}");
        }
        let got = blend_body(&b, &[round(&[e], r)], &BlendOptions::default())
            .ok()
            .unwrap();
        assert_eq!(
            got.faces().len(),
            b.faces().len() + added,
            "bulge {bulge}: the round and its caps"
        );
    }
    let b = lobed_disc(10.0, 48.13).ok().unwrap();
    let e = edge_at(&b, at).ok().unwrap();
    match blend_body(&b, &[round(&[e], r)], &BlendOptions::default()) {
        Err(Ok(InsertError::TooLarge { fits, .. })) => {
            assert!(fits < r && fits > r - 0.01, "fit {fits}");
            // the named radius builds (rows PF3343, PF3394)
            if let Err(e) = blend_body(&b, &[round(&[e], fits)], &BlendOptions::default()) {
                panic!("fit {fits}: {e:?}");
            }
        }
        Err(Ok(e)) => panic!("{e:?}"),
        _ => panic!("bulge 48.13 built"),
    }
}

/// Row `PF1583`: the lobed disc's crest vertices, where the round is capped past the vertex
/// (bulge 49.5 to 49.9), owe the rail end's crossing (`Owed::RailEnd`) and record how far
/// they lie from their own geometry. Main recorded the rail end's distance from the side edge
/// it was read against, 0.2019 to 0.2656 mm, which the cap's edge spans: each lies on its
/// edges' curves and its uses' lifts within about 1e-9. The record holds every such distance,
/// and each edge's own gap at the vertex is within the edge's certified bound.
///
/// The gap is where the rail's interpolant and the cap's section, solved on the round's net,
/// end at the crest's station: the crest falls inside a traced span, so the gap is that span's
/// interpolation error, as the knots fall (2.3e-10 at 49.5 on main, 1.08e-9 once the first span
/// of a leg is cut to the tolerance, row `PF1613`). The 1e-9 cap the test held was where main's
/// knots fell, not a kernel tolerance: it is replaced by the span's certified bound, which the
/// rail edge records (12-07 ruling (B)). An exact station knot at the crest is row `PF1694`.
#[test]
fn the_lobed_disc_s_crest_vertices_record_their_own_gap() {
    let r = 0.5;
    let theta_mid = 15.0_f64.to_radians();
    let at = [55.0 * theta_mid.cos(), 55.0 * theta_mid.sin(), 10.0];
    for bulge in [49.5, 49.55, 49.75, 49.9] {
        let b = lobed_disc(10.0, bulge).ok().unwrap();
        let e = edge_at(&b, at).ok().unwrap();
        let got = blend_body(&b, &[round(&[e], r)], &BlendOptions::default())
            .unwrap_or_else(|e| panic!("bulge {bulge}: {e:?}"));
        let owing: Vec<_> = got
            .vertices()
            .filter(|v| {
                v.accuracy()
                    .is_some_and(|a| a.basis.owed() == Some(Owed::RailEnd))
            })
            .collect();
        assert_eq!(owing.len(), 2, "bulge {bulge}");
        let zone = got.resolution().zone().mm();
        for v in owing {
            let acc = v.accuracy().unwrap().acc.length().mm();
            let mut gap: f64 = 0.0;
            for e in v.edges() {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                for (k, t) in [interval.min(), interval.max()].into_iter().enumerate() {
                    let end = if k == 0 { e.start() } else { e.end() };
                    if end.id() != v.id() {
                        continue;
                    }
                    // the edge's own gap at the vertex, within its certified bound
                    let mut own = (curve.point(t) - v.point()).length();
                    for u in e.uses() {
                        let scx_brep::UseGeom::Pcurve {
                            curve: pc,
                            interval: over,
                        } = u.geom()
                        else {
                            continue;
                        };
                        let s = if k == 0 { over.min() } else { over.max() };
                        let face = got.face(u.fin().face).unwrap();
                        own = own.max((face.surface().point(pc.point(s)) - v.point()).length());
                    }
                    let bound = e.accuracy().map_or(zone, |r| r.acc.length().mm());
                    assert!(
                        own <= bound,
                        "bulge {bulge} {:?} {:?}: gap {own:e} over its bound {bound:e}",
                        v.id(),
                        e.id()
                    );
                    gap = gap.max(own);
                }
            }
            assert!(
                gap <= acc,
                "bulge {bulge} {:?}: gap {gap:e} over {acc:e}",
                v.id()
            );
        }
    }
}

/// Where the spline leaves the arc at the vertex more nearly along it (bulge 49.55 to 49.9,
/// short of the smooth vertex at about 49.92) its side from the rail halves over the trace's
/// first run past the vertex, and the crossing the secant owes lies further past where the
/// run stopped than the run went: the trace runs on, within the reach the pin extends the
/// round over, to the crest, and the round is capped past each vertex as at 49.5. The pin
/// builds each (3 faces added), taking off the arc's round and its run-on to the nearest
/// approach ([`run_on_past_vertex`]); scx refused them as a run-out with no crossing.
/// Measured on the pin: 0.770698814362, 0.779279412964 and 0.786933856783 taken off.
#[test]
fn the_lobed_disc_is_capped_past_the_vertex_where_the_spline_leaves_nearly_along_the_arc() {
    let r = 0.5;
    let theta_mid = 15.0_f64.to_radians();
    let at = [55.0 * theta_mid.cos(), 55.0 * theta_mid.sin(), 10.0];
    for (bulge, pin) in [
        (49.55, 0.770_698_814_362),
        (49.75, 0.779_279_412_964),
        (49.9, 0.786_933_856_783),
    ] {
        let b = lobed_disc(10.0, bulge).ok().unwrap();
        let e = edge_at(&b, at).ok().unwrap();
        let (run_on, crosses) = run_on_past_vertex(bulge, r);
        assert!(!crosses, "bulge {bulge}");
        let got = blend_body(&b, &[round(&[e], r)], &BlendOptions::default())
            .unwrap_or_else(|e| panic!("bulge {bulge}: {e:?}"));
        assert_eq!(got.faces().len(), b.faces().len() + 3, "bulge {bulge}");
        let removed = scx_volume(&b).unwrap() - scx_volume(&got).unwrap();
        let want = capped_round(r) + 2.0 * run_on;
        // the closed form agrees with the pin's measure and with an independent quadrature
        // (adaptive Gauss-Legendre over the spline's parameter to the dip) within 1.4e-9
        assert!(
            (want - pin).abs() <= 2e-9,
            "bulge {bulge}: want {want} pin {pin}"
        );
        // the pin is within 1e-9 of the integral; scx within 1e-9 since its traced cuts'
        // uses record their bound and the volume closes them (row PF1562: 2.2e-7 before,
        // the unrecorded gap leaking about the reference), far inside the 1e-6 the pin's
        // replay of these discs holds
        assert!(
            (removed - want).abs() <= 1e-8,
            "bulge {bulge}: removed {removed} against {want}"
        );
    }
}

/// The pin's `window_plate`: a 240 x 10 x 160 plate with a window through it, its outline two
/// clamped uniform cubic B-splines in (x, z) whose joins at `x = 0` turn by `atan(d / 25)`
/// (tangent at `d = 0`). The window's spans as cubic Beziers. With `one`, each half is one
/// cubic instead (scx's case, the same joins without the joins between spans).
fn window_spans(d: f64, one: bool) -> Vec<[(f64, f64); 4]> {
    if one {
        // each cubic split at its middle (de Casteljau), a region's piece turning less than
        // a half turn
        let halves = |c: [(f64, f64); 4]| {
            let mid = |a: (f64, f64), b: (f64, f64)| (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
            let (p01, p12, p23) = (mid(c[0], c[1]), mid(c[1], c[2]), mid(c[2], c[3]));
            let (p012, p123) = (mid(p01, p12), mid(p12, p23));
            let m = mid(p012, p123);
            [[c[0], p01, p012, m], [m, p123, p23, c[3]]]
        };
        let right = halves([(0.0, -40.0), (107.0, -40.0), (107.0, 60.0), (0.0, 60.0)]);
        let left = halves([
            (0.0, 60.0),
            (-107.0, 60.0 + d),
            (-107.0, -40.0 + d),
            (0.0, -40.0),
        ]);
        return right.into_iter().chain(left).collect();
    }
    window_controls(d)
        .iter()
        .flat_map(|half| {
            let pts: Vec<Point2> = half.iter().map(|q| Point2::new(q.0, q.1)).collect();
            scx_planar::spline::control_beziers(&pts, 3, scx_planar::spline::Closure::Open)
                .unwrap()
                .into_iter()
                .map(|b| {
                    let c = b.controls();
                    [0, 1, 2, 3].map(|i| (c[i].x, c[i].y))
                })
        })
        .collect()
}

/// The pin's `window_plate` outline: two cubic B-splines in (x, z) of nine control points
/// each on clamped uniform knots (six spans), meeting at x = 0 at z = 60 and z = -40. The
/// right half leaves and arrives along x; the left half's second and eighth control points are
/// raised by `d`, so its end tangents stand `atan(d / 25)` off x.
fn window_controls(d: f64) -> [[(f64, f64); 9]; 2] {
    let right = [
        (0.0, -40.0),
        (25.0, -40.0),
        (55.0, -38.0),
        (75.0, -20.0),
        (80.0, 10.0),
        (72.0, 40.0),
        (50.0, 58.0),
        (25.0, 60.0),
        (0.0, 60.0),
    ];
    let left = [
        (0.0, 60.0),
        (-25.0, 60.0 + d),
        (-50.0, 58.0),
        (-72.0, 40.0),
        (-80.0, 10.0),
        (-75.0, -20.0),
        (-55.0, -38.0),
        (-25.0, -40.0 + d),
        (0.0, -40.0),
    ];
    [right, left]
}

/// The outline's halves as the pin draws them, in the plane y = 0.
fn window_halves(d: f64) -> [scx_nurbs::NurbsCurve<3>; 2] {
    let knots: Vec<f64> = [0.0; 3]
        .into_iter()
        .chain((0..=6).map(|i| f64::from(i) / 6.0))
        .chain([1.0; 3])
        .collect();
    window_controls(d).map(|h| {
        scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(3, knots.clone()).unwrap(),
            h.iter().map(|q| [q.0, 0.0, q.1]).collect(),
            None,
        )
        .unwrap()
    })
}

/// The pin's window tool: the outline's two halves moved to `y = -10` and drawn along y
/// by 40, each half's wall one face, as the pin's extrude makes it.
fn window_tool(d: f64) -> Brep {
    let halves = window_halves(d);
    use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace};
    let (y0, y1) = (-10.0, 30.0);
    let at = |c: &scx_nurbs::NurbsCurve<3>, y: f64| {
        scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(3, c.knots().to_vec()).unwrap(),
            c.points().iter().map(|p| [p[0], y, p[2]]).collect(),
            None,
        )
        .unwrap()
    };
    let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let line = |a: Point3, b: Point3| {
        scx_curve::Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(
                scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[a.x, a.y, a.z], [b.x, b.y, b.z]],
                None,
            )
            .unwrap(),
        ))
    };
    let edge = |curve: scx_curve::Curve, ends: [usize; 2]| SplineEdge {
        curve,
        interval: unit,
        ends,
        accuracy: None,
    };
    let nurbs = |c: scx_nurbs::NurbsCurve<3>| scx_curve::Curve::Nurbs(std::sync::Arc::new(c));
    // A0 (0, y0, -40), B0 (0, y0, 60), A1 (0, y1, -40), B1 (0, y1, 60)
    let points = vec![
        Point3::new(0.0, y0, -40.0),
        Point3::new(0.0, y0, 60.0),
        Point3::new(0.0, y1, -40.0),
        Point3::new(0.0, y1, 60.0),
    ];
    let [right, left] = &halves;
    let edges = vec![
        edge(nurbs(at(right, y0)), [0, 1]),
        edge(nurbs(at(left, y0)), [1, 0]),
        edge(nurbs(at(right, y1)), [2, 3]),
        edge(nurbs(at(left, y1)), [3, 2]),
        edge(line(points[0], points[2]), [0, 2]),
        edge(line(points[1], points[3]), [1, 3]),
    ];
    // each wall the half's ruled net along y, as scx's extrude makes a cubic's
    let wall = |c: &scx_nurbs::NurbsCurve<3>| {
        let pts: Vec<[f64; 3]> = c
            .points()
            .iter()
            .flat_map(|p| [[p[0], y0, p[2]], [p[0], y1, p[2]]])
            .collect();
        let net = scx_nurbs_surface::Net::new(c.points().len(), 2, pts).unwrap();
        scx_surface::Surface::Nurbs(std::sync::Arc::new(
            scx_nurbs_surface::NurbsSurface::new(
                scx_nurbs::KnotVector::new(3, c.knots().to_vec()).unwrap(),
                scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                net,
                None,
            )
            .unwrap(),
        ))
    };
    let cap = |y: f64, n: f64| {
        scx_surface::Surface::Plane(scx_surface::Plane::new(
            Frame::new(
                Point3::new(0.0, y, 0.0),
                Vec3::new(0.0, n, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    };
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let body = SplineBody {
        points,
        edges,
        collapsed: Vec::new(),
        faces: vec![
            // the walls' natural normals point into the window: the outside is behind
            SplineFace {
                surface: wall(right),
                front: r,
                loops: vec![vec![(0, f), (5, f), (2, r), (4, r)]],
                pcurves: Vec::new(),
            },
            SplineFace {
                surface: wall(left),
                front: r,
                loops: vec![vec![(1, f), (4, f), (3, r), (5, r)]],
                pcurves: Vec::new(),
            },
            SplineFace {
                surface: cap(y0, -1.0),
                front: f,
                loops: vec![vec![(0, f), (1, f)]],
                pcurves: Vec::new(),
            },
            SplineFace {
                surface: cap(y1, 1.0),
                front: f,
                loops: vec![vec![(2, r), (3, r)]],
                pcurves: Vec::new(),
            },
        ],
        kind: BodyKind::Solid,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_make::spline_body(&body, &cx).unwrap().body
}

/// The window's point and velocity on span `c` at `t`.
fn bezier(c: &[(f64, f64); 4], t: f64) -> ((f64, f64), (f64, f64)) {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let dw = [
        -3.0 * s * s,
        3.0 * s * s - 6.0 * s * t,
        6.0 * s * t - 3.0 * t * t,
        3.0 * t * t,
    ];
    let mix = |w: [f64; 4]| {
        (0..4).fold((0.0, 0.0), |a, i| {
            (a.0 + w[i] * c[i].0, a.1 + w[i] * c[i].1)
        })
    };
    (mix(w), mix(dw))
}

fn window_rim(cs: &mut Vec<Case>) {
    // a_window_rim_round_runs_through_its_near_tangent_joins (#23151): the rounds of the
    // window's front rim meet at its joins at a slight angle, the trims there proved
    // and scx's: each half one cubic, so the rounds run between the joins on one face each
    for (one, d) in [false, true]
        .into_iter()
        .flat_map(|one| [0.0, 0.002, 0.02, 0.05, 0.1, 0.2].map(|d| (one, d)))
    {
        let name = if one {
            "a_window_rim_of_two_cubics_rounds_through_its_near_tangent_joins"
        } else {
            "a_window_rim_round_runs_through_its_near_tangent_joins"
        };
        case(cs, format!("blend.rs::{name}#d{d}"), move || {
            go(|| {
                let spans = window_spans(d, one);
                // the pin's tool is its outline's two halves drawn along y, a face each; the
                // two cubics are a region's eight pieces extruded
                let cut = if one {
                    let doc = Document::default();
                    // the profile in (x, z), drawn on the plane y = 30 and cut back to y = -10
                    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
                    let segs: Vec<Segment> = spans
                        .iter()
                        .map(|c| Segment::cubic(p(c[0]), p(c[1]), p(c[2]), p(c[3])))
                        .collect();
                    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                    let on = Frame::new(
                        Point3::new(0.0, 30.0, 0.0),
                        Vec3::new(0.0, -1.0, 0.0),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap();
                    scx_make::extrude(
                        &region,
                        &on,
                        Span::new(mm(0.0), mm(40.0)),
                        &mut PlainCx::new().cx(&doc),
                    )
                    .unwrap()
                    .body
                } else {
                    window_tool(d)
                };
                let b = minus(&bx([-120.0, 0.0, -70.0], [240.0, 10.0, 160.0]), &cut);
                // the outline's length and area, by 64 x 5-point Gauss on each span
                let (gx, gw) = (
                    [
                        0.0,
                        -0.538_469_310_105_683,
                        0.538_469_310_105_683,
                        -0.906_179_845_938_664,
                        0.906_179_845_938_664,
                    ],
                    [
                        0.568_888_888_888_889,
                        0.478_628_670_499_366,
                        0.478_628_670_499_366,
                        0.236_926_885_056_189,
                        0.236_926_885_056_189,
                    ],
                );
                let (mut length, mut area) = (0.0, 0.0);
                for c in &spans {
                    for k in 0..64 {
                        for (x, w) in gx.iter().zip(gw) {
                            let t = (f64::from(k) + 0.5 * (1.0 + x)) / 64.0;
                            let (q, v) = bezier(c, t);
                            length += w * 0.5 / 64.0 * v.0.hypot(v.1);
                            area += w * 0.5 / 64.0 * 0.5 * (q.0 * v.1 - q.1 * v.0);
                        }
                    }
                }
                // the rim's edges: one per span of the cubics, one per half of the pin's
                let at: Vec<[f64; 3]> = if one {
                    spans
                        .iter()
                        .map(|c| {
                            let (q, _) = bezier(c, 0.5);
                            [q.0, 0.0, q.1]
                        })
                        .collect()
                } else {
                    // (the pin's (+-80, 0, 10) lies about 2 off: its halves' middles here)
                    [3, 9]
                        .map(|i| {
                            let (q, _) = bezier(&spans[i], 0.0);
                            [q.0, 0.0, q.1]
                        })
                        .to_vec()
                };
                let es = at
                    .iter()
                    .map(|p| edge_near(&b, *p))
                    .collect::<Result<Vec<_>, _>>()?;
                let r = 1.0;
                let off = (1.0 - PI / 4.0) * r * r * length
                    + 2.0 * PI * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
                let before = 240.0 * 10.0 * 160.0 - 10.0 * area.abs();
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(before - off, 1e-6 * off / (before - off)),
                ))
            })
        });
    }
}

fn all_cases() -> Vec<Case> {
    let mut cs = Vec::new();
    blend_rs(&mut cs);
    ball_corner(&mut cs);
    bead_chords(&mut cs);
    rollover(&mut cs);
    shallow(&mut cs);
    tolerances_and_refusals(&mut cs);
    post_feet(&mut cs);
    solids(&mut cs);
    ladders(&mut cs);
    chamfer_corner(&mut cs);
    walls(&mut cs);
    hollow(&mut cs);
    boss_rounds(&mut cs);
    fin_on_tube(&mut cs);
    ends_and_joins(&mut cs);
    plate_arc_end(&mut cs);
    box_diff_cyl(&mut cs);
    tight_corners(&mut cs);
    shallow_kink_corner(&mut cs);
    lobed_discs(&mut cs);
    window_rim(&mut cs);
    cs.sort_by(|a, b| a.id.cmp(&b.id));
    cs
}

// ---------------------------------------------------------------------------------------
// The count

fn run_all(cs: &[Case]) -> Vec<(String, Out)> {
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<(usize, Out)>> = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get().min(16));
    std::thread::scope(|s| {
        for _ in 0..threads {
            std::thread::Builder::new()
                .stack_size(64 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::SeqCst);
                        let Some(c) = cs.get(i) else { break };
                        boundaries::enter("blend", &c.id);
                        let o = guarded(|| (c.run)());
                        done.lock().unwrap().push((i, o));
                    }
                })
                .unwrap();
        }
    });
    let mut done = done.into_inner().unwrap();
    done.sort_by_key(|(i, _)| *i);
    done.into_iter()
        .map(|(i, o)| (cs[i].id.clone(), o))
        .collect()
}

fn parse_rank(line: &str) -> Option<(String, u8)> {
    let mut it = line.split(' ');
    let id = it.next()?.to_owned();
    let rank = match (it.next()?, it.next()) {
        ("built", Some("sampled")) => 3,
        ("built", _) => 4,
        ("refused", _) => 2,
        ("unsupported", _) => 1,
        ("differs", _) => 0,
        _ => return None,
    };
    Some((id, rank))
}

#[test]
fn blend_replay_progress() {
    let only = std::env::var("SCX_BLEND_REPLAY_ONLY").ok();
    let cs: Vec<Case> = all_cases()
        .into_iter()
        .filter(|c| only.as_deref().is_none_or(|f| c.id.contains(f)))
        .collect();
    let rows = run_all(&cs);
    let text: String = rows
        .iter()
        .map(|(id, o)| format!("{id} {}\n", o.line()))
        .collect();
    let mut tally: BTreeMap<String, usize> = BTreeMap::new();
    for (_, o) in &rows {
        let kind = o.line().split(' ').next().unwrap_or("").to_owned();
        *tally.entry(kind).or_default() += 1;
    }
    println!("blend replay: {} cases {tally:?}", rows.len());
    let mut bad = boundaries::settle("blend");
    if only.is_some() {
        print!("{text}");
        assert!(bad.is_empty(), "{}", bad.join("\n"));
        return;
    }
    if std::env::var(BLESS).is_ok() {
        COUNTS.bless(&text, "");
        return;
    }
    bad.extend(COUNTS.moved_gaps(&text));
    let expected = COUNTS.expected();
    let was: BTreeMap<String, (u8, &str)> = expected
        .lines()
        .filter_map(|l| {
            let (id, rank) = parse_rank(l)?;
            Some((id, (rank, l.split_once(' ')?.1)))
        })
        .collect();
    for (id, o) in &rows {
        let now = o.line();
        match was.get(id) {
            None => bad.push(format!("{id}: not in the count file ({now})")),
            Some((r, _)) if o.rank() < *r => bad.push(format!("{id}: fell to {now}")),
            // strict (row BL38c): a rise or a new name is a change the file must record, so
            // a stale row cannot hide a later fall to its recorded rank
            Some((r, line)) if *line != now => {
                let how = if o.rank() > *r { "rose" } else { "changed" };
                bad.push(format!("{id}: {how} to {now} from {line} (re-bless)"));
            }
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

/// The blend faces' surfaces, their certified bounds cut out of the text, and those bounds.
fn nets(b: &Brep) -> (String, Vec<f64>) {
    let (mut text, mut bounds) = (String::new(), Vec::new());
    for f in b.faces() {
        let blend = matches!(f.surface(), scx_surface::Surface::Procedural(p)
            if matches!(p.definition(), scx_surface::Definition::Blend(_)));
        if !blend {
            continue;
        }
        let all = format!("{:?}", f.surface());
        let mut parts = all.split("bound: ");
        text.push_str(parts.next().unwrap());
        for p in parts {
            let end = p.find([',', ' ', '}']).unwrap();
            bounds.push(p[..end].parse().unwrap());
            text.push_str(&p[end..]);
        }
    }
    (text, bounds)
}

/// A blend body whose nets cross rail joints reads back with every number and label of its
/// faces as written, bounds apart (row PF729). Each joint's box is proved again on reading and
/// the two boxes' hull taken, so a bound beside a joint can be larger by what the hull adds;
/// the joint stays as stored, so no later round trip adds to it.
#[test]
fn a_blend_across_joints_grows_its_bounds_on_the_first_read_alone() {
    let spans = window_spans(0.0, false);
    let plate = bx([-120.0, 0.0, -70.0], [240.0, 10.0, 160.0]);
    let body = minus(&plate, &window_tool(0.0));
    let es = [3, 9].map(|i: usize| {
        let (q, _) = bezier(&spans[i], 0.0);
        edge_near(&body, [q.0, 0.0, q.1]).ok().unwrap()
    });
    let plain = blend_body(&body, &[round(&es, 1.0)], &BlendOptions::default())
        .ok()
        .unwrap();
    let doc = Document::default();
    let turn = scx_num::math::Affine::rotation(
        Point3::new(3.0, -2.0, 1.5),
        Vec3::new(1.0, 2.0, -0.7),
        0.37,
    )
    .unwrap();
    let mut d = plain.edit();
    d.transform(&turn, &doc).unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let read = |b: &Brep| {
        let t = scx_record::encode(b).unwrap();
        let read = scx_record::decode(&t, &doc, scx_record::Limits::default()).unwrap();
        (t, read)
    };
    let (was, bounds) = nets(&moved);
    assert!(bounds.len() > 2);
    let (bytes, once) = read(&moved);
    let first = nets(&once);
    assert!(first.0 == was, "more than a bound changed");
    assert_eq!(first.1.len(), bounds.len());
    let grew: Vec<f64> = first.1.iter().zip(&bounds).map(|(a, b)| a - b).collect();
    assert!(grew.iter().all(|g| (0.0..=1e-12).contains(g)), "{grew:?}");
    let (again, twice) = read(&once);
    assert!(again == bytes, "the second record differs");
    assert!(
        nets(&twice) == first,
        "the second read changed the faces again"
    );
}

/// Row PF1562: the rounded lobed disc's volume is the same about any reference. Each of
/// its faces is integrated over its own trims; where two faces of an edge leave a gap the
/// divergence theorem's field leaks through it differently for each reference, unless the
/// uses record it and the volume closes the faces onto the edge (01 §2.1). The round's cut
/// by the dipping spline wall is traced; its pcurves stand up to 3.6e-7 apart. Unrecorded,
/// the volume about a point 100 above the disc moved by 2.7e-6 (49.5: 3.8e-6) and the
/// round took 1.6e-7 to 2.2e-7 more off than the reference; recorded, both agree to 1e-9.
#[test]
fn the_rounded_lobed_disc_has_one_volume_about_any_reference() {
    let r = 0.5;
    let theta_mid = 15.0_f64.to_radians();
    let at = [55.0 * theta_mid.cos(), 55.0 * theta_mid.sin(), 10.0];
    let (c, _, _) = lobe(0);
    for bulge in [47.0, 49.5] {
        let b = lobed_disc(10.0, bulge).ok().unwrap();
        let e = edge_at(&b, at).ok().unwrap();
        let got = blend_body(&b, &[round(&[e], r)], &BlendOptions::default())
            .unwrap_or_else(|e| panic!("bulge {bulge}: {e:?}"));
        let about = |p: Option<Point3>| {
            let mut spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-12).unwrap());
            spec.about = p;
            scx_mass::mass(
                &got,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .volume
        };
        let own = about(None);
        for p in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(c[0], c[1], 110.0),
            Point3::new(c[0] + 100.0, c[1] - 100.0, -90.0),
        ] {
            let v = about(Some(p));
            assert!(
                (v - own).abs() <= 1e-9,
                "bulge {bulge}: {v} about {p:?} against {own}"
            );
        }
    }
}

/// Row `PF1288` (WR-300, ruling 12-06): `box_diff_cyl`'s body with the groove's two concave end
/// arcs rounded `big` and every other edge `0.1`, so at each opening corner `K` is much larger
/// than `A` and `B` and the corner vertex lies on the convex side of the rail-rail side on the
/// top face: the side is the WR-300 cubic. The truth: the body is a solid with no findings,
/// and each curved edge on the top face reaches its vertices on the rails' ends, tangent to the
/// rails there.
#[test]
fn a_concave_nxn_corner_with_a_large_k_takes_the_wr300_cubic_tangent_to_the_rails() {
    // (0.3 to 1.2 checked when built; 1.5 is refused by the plan's trace before the corner)
    for big in [1.0] {
        let pocket = scx_make::cylinder(
            &Frame::new(
                Point3::new(-2.5, 5.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
            mm(2.5),
            mm(5.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let b = minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &pocket);
        let (arcs, rest): (Vec<_>, Vec<_>) = b.edges().map(|e| e.id()).partition(|&e| {
            matches!(
                b.edge(e).map(|x| x.shape().clone()),
                Some(EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                })
            )
        });
        assert_eq!(arcs.len(), 2, "big {big}");
        let done = blend_body(
            &b,
            &[round(&rest, 0.1), round(&arcs, big)],
            &BlendOptions::default(),
        )
        .unwrap_or_else(|e| panic!("big {big}: {e:?}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "big {big}");
        assert!(f.is_clean(), "big {big}: {f:?}");
        // the edges lying in the top face y = 5
        let on_top: Vec<(scx_curve::Curve, f64, f64)> = done
            .edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let (a, z) = (interval.min(), interval.max());
                    let flat = (0..=8).all(|k| {
                        (curve.point(a + (z - a) * f64::from(k) / 8.0).y - 5.0).abs() < 1e-9
                    });
                    flat.then(|| (curve.clone(), a, z))
                }
                _ => None,
            })
            .collect();
        let tangent = |c: &scx_curve::Curve, t: f64, a: f64, z: f64| {
            let h = 1e-6 * (z - a);
            let (p, q) = (c.point((t - h).max(a)), c.point((t + h).min(z)));
            let d = q - p;
            d * (1.0 / d.length())
        };
        let mut sides = 0;
        for (c, a, z) in &on_top {
            if matches!(c, scx_curve::Curve::Line(_)) {
                continue;
            }
            let (pa, pz) = (c.point(*a), c.point(*z));
            // the corner sides near the groove's end walls (x = +-2.5), not the rim's rounds
            if (pa.x.abs() - 2.5).abs() > 2.0 || pa.distance(pz) > 4.0 {
                continue;
            }
            // the WR-300 cubic: two spans, its knot in the middle (the parabola has one)
            let scx_curve::Curve::Nurbs(n) = c else {
                panic!("big {big}: a corner side that is not a B-spline");
            };
            let mid = 0.5 * (a + z);
            assert!(
                n.knots().iter().any(|&k| (k - mid).abs() < 1e-9 * (z - a)),
                "big {big}: the side is not the WR-300 cubic"
            );
            for (t, p) in [(*a, pa), (*z, pz)] {
                let rail = on_top.iter().find(|(r, ra, rz)| {
                    matches!(r, scx_curve::Curve::Line(_))
                        && (r.point(*ra).distance(p) < 1e-7 || r.point(*rz).distance(p) < 1e-7)
                });
                let Some((r, ra, rz)) = rail else {
                    continue;
                };
                let (u, v) = (tangent(c, t, *a, *z), tangent(r, *ra, *ra, *rz));
                assert!(
                    u.cross(v).length() < 1e-6,
                    "big {big}: side not tangent at {p:?}"
                );
            }
            sides += 1;
        }
        assert_eq!(sides, 4, "big {big}: one side at each opening corner");
    }
}

/// An L-shaped step in `box_diff_cyl`'s block (`[-5, 5]^3` less a block cut from the corner
/// `x, y > 0` above the step) whose cut is turned by `th` degrees about the axis
/// `(1, ax, 0)` through the top's corner `(0, 0, 5)`, so its two walls lean and the step edge
/// `K` meets the top `T` aslant: the rounds of the top's two edges `A` and `B` meet `K`'s at a
/// concave N x N corner on `T`. `K` blended by `k` (`ask_k`), every other edge rounded `r`.
/// The pin's probe built the same body by `FilletSession::prepare_per_edge_constant_radius`.
fn leaning_step(
    th: f64,
    ax: f64,
    k: f64,
    r: f64,
    ask_k: fn(&[EdgeId], f64) -> BlendAsk,
) -> Result<Brep, String> {
    let t = th.to_radians();
    let u = Vec3::new(1.0, ax, 0.0) * (1.0 / (1.0 + ax * ax).sqrt());
    let rot = |v: Vec3| v * t.cos() + u.cross(v) * t.sin() + u * (u.dot(v) * (1.0 - t.cos()));
    let o = Point3::new(0.0, 0.0, 5.0) + rot(Vec3::new(0.0, 0.0, -5.0));
    let ez = rot(Vec3::new(0.0, 0.0, 1.0));
    let cut = scx_make::block(
        &Frame::new(o, ez, rot(Vec3::new(1.0, 0.0, 0.0))).unwrap(),
        [mm(8.0), mm(8.0), mm(12.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &cut);
    let at = o + ez * 2.5;
    let kk = edge_at(&b, [at.x, at.y, at.z]).ok().unwrap();
    let rest: Vec<EdgeId> = b.edges().map(|e| e.id()).filter(|&e| e != kk).collect();
    blend_body(
        &b,
        &[round(&rest, r), ask_k(&[kk], k)],
        &BlendOptions::default(),
    )
    .map_err(|e| format!("{:?}", e.map(|e| format!("{e:?}"))))
}

/// Row `PF1288` (test-gaps line): the concave N x N corner's side on `T` as the pin's
/// interpolant on built corners. Leaning the step's walls alike (about `(1, -1, 0)`) makes `A`
/// and `B` mirror images, so the side is the circular arc (a rational quadratic); leaning one
/// wall (about `x`) gives the parabola (a plain quadratic). Each body is a solid with no
/// findings and its volume is within `1e-5` of the pin's: the side and the rounds are the
/// pin's, the corner face's interior is not (module docs of `mixed::concave_nxn`; arc 9.2e-6,
/// parabola 9.1e-7 of the pin). No constructed case reaches the cubic Hermite (the rails'
/// meeting behind an end): it stays in coord's test gaps.
#[test]
fn a_concave_nxn_corner_takes_the_pins_arc_or_parabola_on_its_plane_face() {
    // (lean, axis, K, rest, rational, the pin's volume)
    for (th, ax, k, r, rational, pin) in [
        (-15.0, -1.0, 1.0, 0.5, true, 813.627_690_156_889),
        (15.0, 0.0, 0.3, 0.5, false, 897.575_262_748_241),
    ] {
        let done = leaning_step(th, ax, k, r, round).unwrap_or_else(|e| panic!("{th}: {e}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{th}");
        assert!(f.is_clean(), "{th}: {f:?}");
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 1e-5 * pin,
            "{th}: {v} against the pin's {pin}"
        );
        // the corner's side: the one curved edge on the top z = 5 near the step's corner
        let sides: Vec<(usize, bool)> = done
            .edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Nurbs(n),
                    interval,
                } => {
                    let c = scx_curve::Curve::Nurbs(n.clone());
                    let (p, q) = (c.point(interval.min()), c.point(interval.max()));
                    let near =
                        |p: Point3| (p.z - 5.0).abs() < 1e-9 && p.x.abs() < 2.0 && p.y.abs() < 2.0;
                    (near(p) && near(q)).then(|| (n.degree(), n.weights().is_some()))
                }
                _ => None,
            })
            .collect();
        assert_eq!(sides, [(2, rational)], "{th}");
    }
}

/// Row `PF2421` (ruling 12-09, option (b)): `A` and `B` rounded 0.5 and `K` chamfered 0.3 at
/// the concave N x N corner on a curved `T` (`uneven_step_k`, the three edges only). The pin
/// builds it (its `Linear` side, the line in `T`'s parameters lifted, not tangent to the
/// rails: a crease at the mates its fill only meets at stations; docs/12
/// `concave-nxn-chamfer-k-crease`). scx takes the tangent interpolant on `T`, `K`'s flat
/// strip and the exact G1 fill: a Full-clean solid, its side on `T` tangent to the rails
/// (`on_curved_t_near`). Its volume is its own (`CornerVolume::Own`): it sits below the pin's
/// by the sliver between the two sides on `T` (docs/88 blend-rails-3 slice 2). The body's
/// gap to the pin (-1.178e-2 at radius 20) is the sum of two corners' (to 1e-5): this
/// corner's, 1.10e-2 under (`a_three_edge_concave_nxn_corner_with_a_chamfered_k_builds_g1`),
/// and the far end of `K` (`x = 0`, where `K` meets the two step edges, all three concave),
/// 8.0e-4 under at both radii: the pin's convex N x N patch there (row `PF2442`,
/// `a_chamfer_among_rounds_at_a_one_bend_corner_is_the_pins_three_sided_patch`; it was the
/// setback fill, 5.925e-2 over).
#[test]
fn a_concave_nxn_corner_with_a_chamfered_k_on_a_curved_t_builds_g1() {
    // (radius of the side, scx's volume, the pin's)
    for (rr, own, pin) in [
        (20.0, 878.361_808_944_156, 878.373_593_549_770),
        (8.0, 852.818_917_998_542, 852.830_596_508_967),
    ] {
        let shape = "cylinder";
        let at = format!("chamfer {rr}");
        let done = curved_side_k(
            &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            &cyl([5.0 - rr, 0.0, -6.0], rr, 12.0),
            0.3,
            0.5,
            chamfer,
        )
        .unwrap_or_else(|e| panic!("{at}: {e}"));
        let c = Point3::new(5.0 - rr, 0.0, 0.0);
        let off = |p: Point3| match shape {
            "sphere" => ((p - c).length() - rr).abs(),
            _ => ((p.x - c.x).hypot(p.y) - rr).abs(),
        };
        // the corner on T, not the far end's three-sided patch at x = 0 (row PF2442)
        let near = |p: Point3| p.x > 2.0 && (0.0..3.0).contains(&p.y) && (-1.0..2.0).contains(&p.z);
        let v = scx_volume(&done).unwrap();
        eprintln!("{at}: scx {v:.12} pin {pin:.12} diff {:.3e}", v - pin);
        on_curved_t_near(&done, &at, CornerVolume::Own { scx: own, pin }, &off, &near);
        let doc = Document::default();
        let full =
            scx_check::check(&done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(full.list.is_empty(), "{at}: {full:?}");
        let worst =
            corner_seam_angle(&done, &near).expect("the corner face, its sides and normals");
        assert!(
            worst < scx_num::consts::PARALLEL_ANGLE_RAD,
            "{at}: seam angle {worst:.3e}"
        );
    }
}

/// Row `PF2421`: the largest angle (radians) between the normals of the corner face of a
/// concave N x N corner (the NURBS face of four edges whose ends all lie `near`) and of each
/// neighbour, along each of its four edges from 1% to 99% of the edge: 0 where the face is G1
/// to its neighbours along the whole of each side. The ends are left out: at a kinked corner
/// (`fa`, `fb`) the face has no normal.
fn corner_seam_angle(done: &Brep, near: &dyn Fn(Point3) -> bool) -> Option<f64> {
    let corner = done.faces().find(|f| {
        matches!(f.surface(), scx_surface::Surface::Nurbs(_))
            && f.uses().count() == 4
            && f.uses().all(|u| near(u.start().point()))
    })?;
    let mut worst: f64 = 0.0;
    for u in corner.uses() {
        let e = u.edge();
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            return None;
        };
        let other = e.uses().find(|o| o.face().id() != corner.id())?;
        let (
            scx_brep::UseGeom::Pcurve { curve: pc, .. },
            scx_brep::UseGeom::Pcurve { curve: qc, .. },
        ) = (u.geom(), other.geom())
        else {
            return None;
        };
        for i in 1..=99 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 100.0;
            let side = [scx_nurbs::Approach::Below; 2];
            let n = corner.surface().normal(pc.point(t), side)?;
            let m = other.face().surface().normal(qc.point(t), side)?;
            worst = worst.max(n.as_vec().cross(m.as_vec()).length().asin());
        }
    }
    Some(worst)
}

/// Row `PF2421`: the three edges only, `A` and `B` rounded 0.5 and `K` chamfered 0.3, on a
/// cylinder or sphere `T` of radius `rr` (the pin's probe with `REST=0`).
fn three_edge_chamfer_k(shape: &str, rr: f64) -> Result<Brep, String> {
    three_edges(shape, rr, [0.5, 0.5, 0.3], chamfer)
}

/// The three corner edges only of `curved_step` (a cylinder or sphere `T` of radius `rr`)
/// or, for `notch`, of the block `[-5, 5]^3` less `[0, 6]^3` (a plane `T`): `A` and `B`
/// rounded `ra` and `rb`, `K` blended `rk` by `ask_k` (the pin's probe with `REST=0`).
fn three_edges(
    shape: &str,
    rr: f64,
    [ra, rb, rk]: [f64; 3],
    ask_k: fn(&[EdgeId], f64) -> BlendAsk,
) -> Result<Brep, String> {
    let at = |b: &Brep, p: [f64; 3]| edge_at(b, p).map_err(|e| format!("{e:?}"));
    if shape == "notch" {
        let b = minus(
            &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            &bx([0.0, 0.0, 0.0], [6.0, 6.0, 6.0]),
        );
        let (a, bb, kk) = (
            at(&b, [2.5, 0.0, 5.0])?,
            at(&b, [0.0, 2.5, 5.0])?,
            at(&b, [0.0, 0.0, 2.5])?,
        );
        return blend_body(
            &b,
            &[round(&[a], ra), round(&[bb], rb), ask_k(&[kk], rk)],
            &BlendOptions::default(),
        )
        .map_err(|e| format!("{:?}", e.map(|e| format!("{e:?}"))));
    }
    let side = if shape == "sphere" {
        scx_make::sphere(
            &frame(5.0 - rr, 0.0, 0.0),
            mm(rr),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    } else {
        cyl([5.0 - rr, 0.0, -6.0], rr, 12.0)
    };
    let b = op(
        &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
        &side,
        BooleanOp::Intersect,
    );
    let b = minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]));
    let sphere = shape == "sphere";
    let x = |y: f64, z: f64| 5.0 - rr + (rr * rr - y * y - if sphere { z * z } else { 0.0 }).sqrt();
    let a = at(&b, [x(1.0, 2.5), 1.0, 2.5])?;
    let bb = at(&b, [x(3.0, 0.0), 3.0, 0.0])?;
    let kk = at(&b, [2.5, 1.0, 0.0])?;
    blend_body(
        &b,
        &[round(&[a], ra), round(&[bb], rb), ask_k(&[kk], rk)],
        &BlendOptions::default(),
    )
    .map_err(|e| format!("{:?}", e.map(|e| format!("{e:?}"))))
}

/// Row `PF2421` (ruling 12-09): the three corner edges only, `A` and `B` rounded 0.5 and `K`
/// chamfered 0.3, on a cylinder or sphere `T` (the pin's probe with `REST=0`). scx builds
/// the tangent interpolant on `T`, `K`'s flat strip and the kinked corner fill: a solid with
/// no findings at `Scope::Full` (the rib edges' radius read by its limit at their stopped
/// ends, `ShapeCheck`), the fill G1 to every neighbour along each side (within the parallel
/// angle `faces_tangent` uses) and the side on `T` tangent to the rails. Its volume is its
/// own: 1.09e-2 to 1.21e-2 under the pin's, the sliver between the pin's side on `T` (a line
/// in `T`'s parameters, not tangent to the rails) and scx's (docs/12
/// `concave-nxn-chamfer-k-crease`).
#[test]
fn a_three_edge_concave_nxn_corner_with_a_chamfered_k_builds_g1() {
    // (T, radius of T, scx's volume, the pin's)
    for (shape, rr, own, pin) in [
        ("cylinder", 20.0, 883.929_490_275_120, 883.940_473_675_201),
        ("cylinder", 8.0, 857.902_026_658_385, 857.912_903_963_250),
        ("cylinder", 12.0, 872.918_156_724_210, 872.929_400_306_229),
        ("sphere", 20.0, 866.918_449_325_445, 866.929_949_898_401),
        ("sphere", 12.0, 843.446_941_122_462, 843.459_059_512_797),
        ("sphere", 8.0, 809.274_151_835_007, 809.286_117_877_571),
    ] {
        let at = format!("{shape} {rr}");
        let done = three_edge_chamfer_k(shape, rr).unwrap_or_else(|e| panic!("{at}: {e}"));
        let c = Point3::new(5.0 - rr, 0.0, 0.0);
        let off = |p: Point3| match shape {
            "sphere" => ((p - c).length() - rr).abs(),
            _ => ((p.x - c.x).hypot(p.y) - rr).abs(),
        };
        let near = |p: Point3| (0.0..3.0).contains(&p.y) && (-1.0..2.0).contains(&p.z);
        on_curved_t_near(&done, &at, CornerVolume::Own { scx: own, pin }, &off, &near);
        let doc = Document::default();
        let full =
            scx_check::check(&done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(full.list.is_empty(), "{at}: {full:?}");
        let worst =
            corner_seam_angle(&done, &near).expect("the corner face, its sides and normals");
        assert!(
            worst < scx_num::consts::PARALLEL_ANGLE_RAD,
            "{at}: seam angle {worst:.3e}"
        );
    }
}

/// Row `PF2421` (ruling 12-09, its plane clause): a chamfered `K` at a concave N x N corner
/// on a plane `T` builds by the same path as on a curved `T`, with no code of its own. The
/// pin refuses it (its `Linear` side's corner test unitizes a zero curvature:
/// `corner_edges_not_computed`, docs/12 `concave-nxn-chamfer-k-refuses`), so the volumes are
/// scx's own: a solid with no findings at `Scope::Full`, its corner fill G1 to every
/// neighbour along each side. Was `a_concave_nxn_corner_with_a_chamfered_k_is_refused_as_the_pin_refuses_it`
/// (row `PF1288`), which asserted the refusal. The leaning steps' far end of `K`, where it
/// meets the step's two rounded edges, is the pin's convex N x N patch (row `PF2442`; was the
/// setback fill, 6.005e-2 more).
#[test]
fn a_concave_nxn_corner_with_a_chamfered_k_on_a_plane_t_builds_g1() {
    let corner = Point3::new(0.0, 0.0, 5.0);
    let near = |p: Point3| (p - corner).length() < 2.0;
    // (what, the body, scx's volume)
    let cases: [(&str, Result<Brep, String>, f64); 3] = [
        (
            "lean 15",
            leaning_step(15.0, -1.0, 0.3, 0.5, chamfer),
            908.268_390_674_126,
        ),
        (
            "lean 0",
            leaning_step(0.0, 0.0, 0.3, 0.5, chamfer),
            868.705_260_745_272,
        ),
        (
            "notch",
            three_edges("notch", 0.0, [0.5, 0.5, 0.3], chamfer),
            874.683_195_853_698,
        ),
    ];
    for (at, done, own) in cases {
        let done = done.unwrap_or_else(|e| panic!("{at}: {e}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Full).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{at}");
        assert!(f.list.is_empty(), "{at}: {f:?}");
        let v = scx_volume(&done).unwrap();
        assert!((v - own).abs() <= 1e-6, "{at}: {v} against scx's own {own}");
        let worst =
            corner_seam_angle(&done, &near).expect("the corner face, its sides and normals");
        assert!(
            worst < scx_num::consts::PARALLEL_ANGLE_RAD,
            "{at}: seam angle {worst:.3e}"
        );
    }
}

/// Row `PF1663`: a leaning L-step whose walls meet the top at 60 degrees or less, so the top's
/// rounds sweep 120 degrees or more. Each round is one rational quadratic in v
/// (`mixed::round::round_patch`), which holds any arc short of a half turn; it refused at 120
/// degrees (`NotClosedForm`), a bound with no pin counterpart (the pin's rounds are its
/// B-spline blend surfaces). Built, a solid with no findings, within `2e-5` of the pin's
/// volume (the corner face's interior is not the pin's; at lean 25 about `x`, outside this
/// change, scx already sits 1.2e-5 under the pin).
#[test]
fn a_concave_nxn_corner_beside_a_round_of_a_third_of_a_turn_or_more_builds() {
    // (lean, axis, K, rest, the pin's volume)
    for (th, ax, k, r, pin) in [
        (30.0, 0.0, 0.2, 0.5, 920.997_950_154_457),
        (45.0, -3.0, 0.3, 0.5, 954.537_147_721_052),
    ] {
        let done = leaning_step(th, ax, k, r, round).unwrap_or_else(|e| panic!("{th}: {e}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{th}");
        assert!(f.is_clean(), "{th}: {f:?}");
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 2e-5 * pin,
            "{th}: {v} against the pin's {pin}"
        );
    }
}

/// Row `PF1664`: `box_diff_cyl`'s block `[-5, 5]^3` with its `+x` side the cylinder about `z`
/// of radius `rr` through `x = 5` at `y = 0`, less the block `x >= 0, 1 <= y, z >= 0` (an
/// L-step): the step's edge `K` along `x` (at `y = 1, z = 0`) ends on the curved side `T`,
/// where the rounds of `T`'s two edges `A` (a cylinder, along `z`) and `B` (a torus, about
/// the side's axis) meet `K`'s at a concave N x N corner on a curved `T`. `K` rounded `k`,
/// every other edge `r` but the side's seam line (`x = 5, y = 0`), as the pin's probe.
fn curved_step(rr: f64, k: f64, r: f64) -> Result<Brep, String> {
    curved_side(
        &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
        &cyl([5.0 - rr, 0.0, -6.0], rr, 12.0),
        k,
        r,
    )
}

/// Row `PF1664`: the block `blk` cut to the solid `side`, less the L-step `x >= 0, y >= 1,
/// z >= 0`, `K` (along `x` at `y = 1, z = 0`) rounded `k`, every other edge `r` but the
/// side's seams (an edge with both sides on one face).
fn curved_side(blk: &Brep, side: &Brep, k: f64, r: f64) -> Result<Brep, String> {
    curved_side_k(blk, side, k, r, round)
}

/// [`curved_side`] with `K` blended by `ask_k`.
fn curved_side_k(
    blk: &Brep,
    side: &Brep,
    k: f64,
    r: f64,
    ask_k: fn(&[EdgeId], f64) -> BlendAsk,
) -> Result<Brep, String> {
    let b = op(blk, side, BooleanOp::Intersect);
    let b = minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]));
    let kk = edge_at(&b, [2.5, 1.0, 0.0]).ok().unwrap();
    let rest: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
            e.id() != kk && !(fs.len() == 2 && fs[0] == fs[1])
        })
        .map(|e| e.id())
        .collect();
    blend_body(
        &b,
        &[round(&rest, r), ask_k(&[kk], k)],
        &BlendOptions::default(),
    )
    .map_err(|e| format!("{:?}", e.map(|e| format!("{e:?}"))))
}

/// Row `PF1664` rest: `box_diff_cyl`'s block `[-5, 5]^3` with its `+x` side the sphere of
/// radius `rr` about `(5 - rr, 0, 0)` (through `x = 5` at `y = z = 0`), less the L-step as
/// `curved_step`: `A` and `B` are tori (the rounds of the sphere's circles on `y = 1` and
/// `z = 0`), `K` rounded `k`, every other edge `r` but the sphere's seam, as the pin's probe.
fn sphere_step(rr: f64, k: f64, r: f64) -> Result<Brep, String> {
    let side = scx_make::sphere(
        &frame(5.0 - rr, 0.0, 0.0),
        mm(rr),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    curved_side(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &side, k, r)
}

/// The volume `on_curved_t` asserts.
#[derive(Clone, Copy)]
enum CornerVolume {
    /// Within `1e-5` of the pin's.
    Pin(f64),
    /// Row `PF1716`: scx's own volume `scx` within `1e-6` (a regression value), the pin's
    /// `pin` recorded only. At `K` 1.0 every curved-`T` body sits 8.8e-6 to 1.5e-5 over the
    /// pin: a fill-shape difference (the corner interior is not unique; ruled as `PF1712`
    /// and `BL29c`, no bar raised). scx's volume is its body's: its certified enclosure
    /// (`enclose_volume`, width 1e-4) holds it and a tessellation at chord 1e-3 and 5e-4,
    /// extrapolated, lands within 4.5e-4 of it, against gaps of 7.5e-3 to 1.2e-2. Both sides
    /// on `T` meet the same ends; scx's lies on `T` (1e-14), the pin's is off `T` by 1e-6 to
    /// 4.8e-6 and from scx's by 1.5e-3 to 1.1e-2 inside (docs/88 blend-rails7 slice 1).
    /// Row `PF2253` (12-06): each body's two plane-`T` corners (on `y = 5` and `z = 5`) where
    /// a ball of 0.5 rolls round a 0.5 upright are the exact ring torus (major 1), not a
    /// Coons fill. That adds 1.392e-3 per body, so every `scx` value rose by that much. The
    /// pin's faces there are the same tori (within 2.1e-15, row `PF2308`'s probe), so the gap
    /// to the pin is the curved-`T` corner's.
    Own { scx: f64, pin: f64 },
    /// Row `PF7279`: the volume the rolled ball leaves, from outside the kernel (scx-blend's
    /// `odd_edge`), within `1e-7` of it (`3e-5` under Sample); the pin's `pin` recorded only, its patch no ball's.
    Ball { truth: f64, pin: f64 },
}

/// The edges of the faces of `done` whose surface is `T`: within `1e-9` of it by `off` at nine
/// points of the face's parameter box, wherever its fitted edges lie.
fn edges_of(done: &Brep, off: &dyn Fn(Point3) -> f64) -> Vec<(scx_curve::Curve, f64, f64)> {
    let on = |f: scx_brep::Face<'_>| {
        f.uv_box().is_some_and(|uv| {
            (0..9).all(|i| {
                let part = |j: i32| 0.1 + 0.4 * f64::from(j);
                let at = Point2::new(
                    uv.x_min() + uv.x_length() * part(i % 3),
                    uv.y_min() + uv.y_length() * part(i / 3),
                );
                off(f.surface().point(at)) < 1e-9
            })
        })
    };
    done.edges()
        .filter(|e| e.uses().any(|u| on(u.face())))
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some((curve.clone(), interval.min(), interval.max()))
            }
            _ => None,
        })
        .collect()
}

/// Row `PF1664`: a concave N x N corner on a curved `T` as the pin builds it: `done` is a
/// solid with no findings and the volume `want` asserts (the corner face's interior is not
/// the pin's), and the side on `T` (the one B-spline edge near the corner whose points
/// are within `1e-9` of `T` by `off`) lies on `T` (it is composed with `T`'s patch exactly)
/// and leaves each end tangent to the rail it meets there (the other edge on `T` at that
/// end, within `1e-6` of it: a net round's rail is traced).
fn on_curved_t(done: &Brep, at: &str, want: CornerVolume, off: &dyn Fn(Point3) -> f64) {
    let near = |p: Point3| (0.0..3.0).contains(&p.y) && (-1.0..2.0).contains(&p.z);
    on_curved_t_near(done, at, want, off, &near);
}

/// [`on_curved_t`] with the side's ends looked for where `near` holds.
fn on_curved_t_near(
    done: &Brep,
    at: &str,
    want: CornerVolume,
    off: &dyn Fn(Point3) -> f64,
    near: &dyn Fn(Point3) -> bool,
) {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let f = scx_check::check(done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
    assert_eq!(f.class, scx_check::Class::Solid, "{at}");
    assert!(f.is_clean(), "{at}: {f:?}");
    let v = scx_volume(done).unwrap();
    match want {
        CornerVolume::Pin(pin) => assert!(
            (v - pin).abs() <= 1e-5 * pin,
            "{at}: {v} against the pin's {pin}"
        ),
        CornerVolume::Own { scx, pin } => assert!(
            (v - scx).abs() <= 1e-6,
            "{at}: {v} against scx's own {scx} (the pin's {pin})"
        ),
        CornerVolume::Ball { truth, pin } => {
            // a deferred round's fit under Sample moves the body by its tolerance over the strip
            let within = if crate::proofs::proofs().defers() {
                3e-5
            } else {
                1e-7
            };
            assert!(
                (v - truth).abs() <= within,
                "{at}: {v} against the ball's {truth} (the pin's {pin})"
            );
        }
    }
    // the edges on T within `within`: the side within 1e-9, a rail within the accuracy of
    // a net round's traced rail
    let on_t = |within: f64| -> Vec<(scx_curve::Curve, f64, f64)> {
        done.edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let (a, z) = (interval.min(), interval.max());
                    let all = (0..=16)
                        .all(|i| off(curve.point(a + (z - a) * f64::from(i) / 16.0)) < within);
                    all.then(|| (curve.clone(), a, z))
                }
                _ => None,
            })
            .collect()
    };
    // a deferred round's edge on `T` is its fit, not within 1e-9 of it: `T`'s edges are then the
    // ones its own face uses
    let fitted = matches!(want, CornerVolume::Ball { .. }) && crate::proofs::proofs().defers();
    let (on_side, rails) = if fitted {
        let edges = edges_of(done, off);
        (edges.clone(), edges)
    } else {
        (on_t(1e-9), on_t(1e-6))
    };
    let sides: Vec<_> = on_side
        .iter()
        .filter(|(c, a, z)| {
            matches!(c, scx_curve::Curve::Nurbs(_)) && near(c.point(*a)) && near(c.point(*z))
        })
        .collect();
    assert_eq!(sides.len(), 1, "{at}: one side on T");
    let (c, a, z) = sides[0];
    // each curve's own derivative at its end, from inside its run
    let tangent = |c: &scx_curve::Curve, t: f64, a: f64, _z: f64| {
        let side = if t <= a {
            scx_nurbs::Approach::Above
        } else {
            scx_nurbs::Approach::Below
        };
        let d = c.jet::<1>(t, side).d[0];
        d * (1.0 / d.length())
    };
    for t in [*a, *z] {
        let p = c.point(t);
        let (r, ra, rz) = rails
            .iter()
            .find(|(r, ra, rz)| {
                (r, ra, rz) != (c, a, z)
                    && (r.point(*ra).distance(p) < 1e-7 || r.point(*rz).distance(p) < 1e-7)
            })
            .unwrap();
        let rt = if r.point(*ra).distance(p) < 1e-7 {
            *ra
        } else {
            *rz
        };
        let (u, w) = (tangent(c, t, *a, *z), tangent(r, rt, *ra, *rz));
        assert!(
            u.cross(w).length() < 1e-6,
            "{at}: side not tangent at {p:?}"
        );
    }
}

/// Row `PF1664`: the concave N x N corner on a cylinder `T` (`curved_step`), as the pin
/// builds it (the pin's probe at 303f928276; `on_curved_t`). Radius 8 with `K` 1.0 asserts
/// scx's own volume (row `PF1716`, 8.8e-6 over the pin).
#[test]
fn a_concave_nxn_corner_on_a_curved_face_takes_the_pins_route() {
    use CornerVolume::{Own, Pin};
    // (radius of the side, K, the volume)
    for (rr, k, want) in [
        (20.0, 0.3, Pin(878.249_224_135_011)),
        (20.0, 1.0, Pin(879.248_684_980_870)),
        (8.0, 0.3, Pin(852.706_879_172_222)),
        (
            8.0,
            1.0,
            Own {
                scx: 853.703_822_145,
                pin: 853.694_903_446_897,
            },
        ),
    ] {
        let done = curved_step(rr, k, 0.5).unwrap_or_else(|e| panic!("{rr} {k}: {e}"));
        let off = |p: Point3| ((p.x - (5.0 - rr)).hypot(p.y) - rr).abs();
        on_curved_t(&done, &format!("{rr} {k}"), want, &off);
    }
}

/// Row `PF2059`: `box_diff_cyl` (the 10 mm cube about the origin less the 2.5 mm half-pipe
/// along `x` in its `+y` side, 5 mm long) with that side `T` the cylinder about `z` of radius
/// `rr` through `y = 5` at `x = 0`, every edge rounded `r`. At `r` 1.0 the rounds' rails leave
/// their faces past the pocket's four concave N x N corners on `T` (row `PT67h`), so each
/// corner is the pin's fill, whose side on `T` lies on the cylinder; it was refused
/// `concave_nxn_curved_fill`. At `r` 0.5 no rail leaves past `V` (the exact fill): both build,
/// 925.099808809824 the pin's. At radius 10 and `r` 1.0 both refuse.
///
/// The truth: the body is symmetric in the planes `x = 0` and `z = 0`, so its four quarters
/// have one volume and each face its mirror images. scx keeps both (its quarters agree to 12
/// digits; this test checks the faces). The pin (303f928276) does not: two
/// opposite quarters are each 0.1765 mm^3 below the other two at radius 20 (0.1286 at 40,
/// 0.1028 at 200, 0.1023 at 1000), while on the plane `T` all four agree, so the pin's body
/// jumps as `T` flattens (docs/12 `concave-nxn-curved-fill-lopsided`). Its whole volume,
/// 907.074064158101, is therefore not the one to match; four times its larger quarter,
/// 907.427161043553, is. scx is `1.43e-4` over that: the fill's interior is built in a chart
/// of `T` where the pin fits a lift of a curve in `T`'s parameters, and the gap shrinks with
/// `T`'s curvature to the plane's own (per quarter 0.0325 at radius 20, 0.0174 at 40, 0.0109
/// at 200, 0.0056 at 1000, 0.0051 on the plane), so the bound is `1.5e-4`.
/// The `PF2059` body at side radius `rr` (above).
fn pf2059_slot(rr: f64) -> Brep {
    let side = cyl([0.0, 5.0 - rr, -6.0], rr, 12.0);
    let b = op(
        &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
        &side,
        BooleanOp::Intersect,
    );
    let pocket = scx_make::cylinder(
        &Frame::new(
            Point3::new(-2.5, 5.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
        mm(2.5),
        mm(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    minus(&b, &pocket)
}

/// Rounds every edge of the `PF2059` body at side radius `rr` by `r` and checks it is a clean
/// Solid within `bound` of `pin`; with `mirrors`, also Full-clean with each face's mirror
/// images in `x = 0` and `z = 0` of its area. One `#[test]` per case so they run in parallel.
#[allow(clippy::panic)]
fn pf2059_case(rr: f64, r: f64, pin: f64, bound: f64, mirrors: bool) {
    let b = pf2059_slot(rr);
    let all: Vec<EdgeId> = b.edges().map(|e| e.id()).collect();
    let at = format!("rr {rr} r {r}");
    let done = blend_body(&b, &[round(&all, r)], &BlendOptions::default())
        .unwrap_or_else(|e| panic!("{at}: {e:?}"));
    let doc = Document::default();
    let found = |scope| scx_check::check(&done, &mut PlainCx::new().cx(&doc), scope).unwrap();
    let import = found(scx_check::Scope::Import);
    assert_eq!(import.class, scx_check::Class::Solid, "{at}");
    assert!(import.is_clean(), "{at}: {import:?}");
    let v = scx_volume(&done).unwrap();
    assert!(
        (v - pin).abs() <= bound * pin,
        "{at}: {v} against the pin's {pin}"
    );
    if !mirrors {
        return;
    }
    // newly built: no finding in full; the pairs it leaves undecided (the fills
    // against their neighbours, as for the plane `T`'s fill on main) are not findings
    let full = found(scx_check::Scope::Full);
    assert!(full.list.is_empty(), "{at}: {full:?}");
    // symmetric in x = 0 and z = 0: each face's mirror images have its area
    let faces: Vec<(Point3, f64)> = done
        .faces()
        .map(|f| {
            let pts: Vec<Point3> = f
                .loops()
                .flat_map(|l| l.uses().map(|u| u.start().point()))
                .collect();
            let n = pts.len() as f64;
            let c = pts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |c, p| {
                c + (*p - Point3::new(0.0, 0.0, 0.0))
            }) / n;
            let a = scx_mass::face_area(
                f,
                scx_mass::RelAccuracy::new(ACCURACY).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            (Point3::new(c.x, c.y, c.z), a)
        })
        .collect();
    for &(c, a) in &faces {
        for m in [Point3::new(-c.x, c.y, c.z), Point3::new(c.x, c.y, -c.z)] {
            let twin = faces
                .iter()
                .find(|(d, _)| (*d - m).length() < 1e-6)
                .unwrap_or_else(|| panic!("{at}: no face mirrors the one about {c:?}"));
            assert!(
                (twin.1 - a).abs() <= 1e-8 * a,
                "{at}: {a} and {} at {c:?}",
                twin.1
            );
        }
    }
}

/// `PF2059` at radius 20, `r` 1.0: four times the pin's larger quarter, bound `1.5e-4`.
#[test]
fn a_concave_nxn_corner_with_a_rail_leaving_past_it_on_a_cylinder_takes_the_pins_fill() {
    pf2059_case(20.0, 1.0, 907.427_161_043_553, 1.5e-4, true);
}

/// `PF2059` at radius 20, `r` 0.5: no rail leaves past `V`; the pin's whole body.
#[test]
fn a_concave_nxn_corner_on_a_cylinder_with_no_rail_leaving_matches_the_pin() {
    pf2059_case(20.0, 0.5, 925.099_808_809_824, 1e-4, false);
}

/// `PF2059` at radius 10, `r` 1.0: both refuse.
#[test]
fn a_concave_nxn_corner_on_a_tight_cylinder_is_refused() {
    let b = pf2059_slot(10.0);
    let all: Vec<EdgeId> = b.edges().map(|e| e.id()).collect();
    assert!(blend_body(&b, &[round(&all, 1.0)], &BlendOptions::default()).is_err());
}

/// The prism of the cubic Bezier wall from `(5, -5.5)` to `(5, 5.5)` with inner points
/// `(5 + bulge, -2)`, `(5 + bulge, 2)`, closed by lines at `x = -6`, from `z = -6` to `6`.
fn cubic_wall(bulge: f64) -> Brep {
    let p = Point2::new;
    let profile = vec![
        Segment::line(p(-6.0, -5.5), p(5.0, -5.5)),
        Segment::Cubic {
            start: p(5.0, -5.5),
            c1: p(5.0 + bulge, -2.0),
            c2: p(5.0 + bulge, 2.0),
            end: p(5.0, 5.5),
        },
        Segment::line(p(5.0, 5.5), p(-6.0, 5.5)),
        Segment::line(p(-6.0, 5.5), p(-6.0, -5.5)),
    ];
    let doc = Document::default();
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &frame(0.0, 0.0, -6.0),
        Span::new(mm(0.0), mm(12.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Row `PF2005`: `a_concave_nxn_corner_on_a_nurbs_face_takes_the_pins_route`'s L-step on the
/// cubic wall (bulge 0 a plane) with every edge rounded 0.5 but the step edge `K` (rounded
/// `k`) and `Eu`, the wall's edge on the floor `z = 0` (through `(x, 2.796875, 0)`, the
/// Bezier at `t = 0.75`). The vertex `V = (5, 1, 0)` is a 3x2 corner (`K` concave, the
/// vertical edge `A` convex, `Eu` sharp), but the two-convex corners at `(0, 1, 5)` and
/// `(0, 5, 0)` send the body through BL11's two passes, where `K` and `A` fall in different
/// passes. Built so with no 3x2, `A` was capped at `z = k` and the arc where `K`'s round meets
/// the wall left sharp; the second pass now builds the pin's 3x2 corner on `K`'s finished
/// round (`three_two::after`): each body is a clean solid of the pin's 47 faces within `1e-5`
/// of the pin's volume (its probe at 303f928276). On the curved walls `Eu` is the traced
/// meeting of the Bezier wall and the floor, continued past `fv0` by tracing it on (row
/// `PF2004`'s route), and the convex round a rolling ball on the wall, its rails run past `w`.
#[test]
fn a_three_two_corner_split_across_the_mixed_passes_builds() {
    // (the bulge, Eu's x at y = 2.796875, K, the pin's volume)
    for (bulge, x, k, pin) in [
        (0.0, 5.0, 0.3, 893.800_148_347_889),
        (0.0, 5.0, 1.0, 894.794_249_938_729),
        (0.8, 5.45, 0.3, 929.899_459_803_214),
        (0.8, 5.45, 1.0, 931.005_309_612_686),
        (2.0, 6.125, 0.3, 983.856_380_627_576),
        (2.0, 6.125, 1.0, 985.128_114_087_056),
    ] {
        let b = op(
            &bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
            &cubic_wall(bulge),
            BooleanOp::Intersect,
        );
        let b = minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]));
        let kk = edge_at(&b, [2.5, 1.0, 0.0]).ok().unwrap();
        let eu = edge_at(&b, [x, 2.796_875, 0.0]).ok().unwrap();
        let rest: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
                e.id() != kk && e.id() != eu && !(fs.len() == 2 && fs[0] == fs[1])
            })
            .map(|e| e.id())
            .collect();
        let got = blend_body(
            &b,
            &[round(&rest, 0.5), round(&[kk], k)],
            &BlendOptions::default(),
        );
        let done = got.unwrap_or_else(|e| panic!("{bulge} {k}: {e:?}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{bulge} {k}");
        assert!(f.is_clean(), "{bulge} {k}: {f:?}");
        assert_eq!(
            done.faces().count(),
            47,
            "{bulge} {k}: the pin's face count"
        );
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 1e-5 * pin,
            "{bulge} {k}: {v} against the pin's {pin}"
        );
    }
}

/// The 10 cube about the origin less an L-step whose wall `T` is the cylinder about the line
/// `y = cy, z = 0` (along `x`) of radius `r` through `(x, 1, 0)`, rising from `z = 0` to the
/// cube's top, the step from `x = 0` on (`three_two_split_on_a_curved_t`).
fn curved_t_step(cy: f64, r: f64) -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let top = 5.5_f64;
    let ytop = cy + (r * r - top * top).sqrt();
    let profile = vec![
        Segment::arc(p(cy, 0.0), p(1.0, 0.0), p(ytop, top), Sense::Forward),
        Segment::line(p(ytop, top), p(7.0, top)),
        Segment::line(p(7.0, top), p(7.0, 0.0)),
        Segment::line(p(7.0, 0.0), p(1.0, 0.0)),
    ];
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let on = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let notch = scx_make::extrude(
        &region,
        &on,
        Span::new(mm(0.0), mm(30.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &notch)
}

/// `a_three_two_corner_split_across_the_mixed_passes_builds` with the step's wall `T` a
/// cylinder (`curved_t_step`): `K`, the step's floor edge `(x, 1, 0)`, rounded 1, `Eu` the
/// cube's edge on the floor at `x = 5` sharp, every other edge 0.5. The 3x2 corner at
/// `V = (5, 1, 0)` falls across BL11's passes with `T` curved, which the pin builds (its probe
/// at 303f928276: 47 faces, valid).
#[test]
fn a_three_two_corner_split_across_the_mixed_passes_on_a_curved_t_builds() {
    // (the wall's centre y, its radius, the pin's volume)
    for (cy, r, pin) in [
        (-5.0, 6.0, 874.919_134_669_850),
        (-11.0, 12.0, 885.889_082_107_734),
    ] {
        let b = curved_t_step(cy, r);
        let kk = edge_at(&b, [2.5, 1.0, 0.0]).ok().unwrap();
        let eu = edge_at(&b, [5.0, 2.796_875, 0.0]).ok().unwrap();
        let rest: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
                e.id() != kk && e.id() != eu && !(fs.len() == 2 && fs[0] == fs[1])
            })
            .map(|e| e.id())
            .collect();
        let got = blend_body(
            &b,
            &[round(&rest, 0.5), round(&[kk], 1.0)],
            &BlendOptions::default(),
        );
        let done = got.unwrap_or_else(|e| panic!("{cy} {r}: {e:?}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{cy} {r}");
        assert!(f.is_clean(), "{cy} {r}: {f:?}");
        assert_eq!(done.faces().count(), 47, "{cy} {r}: the pin's face count");
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 1e-5 * pin,
            "{cy} {r}: {v} against the pin's {pin}"
        );
    }
}

/// The 10 cube about the origin less an L-step whose floor is the cylinder about the line
/// `x = 0, z = -20` (along `y`) of radius 20 through the origin, a dome, from `y = 1` on, its
/// wall `T` the plane `y = 1` from `x = 0` on (`three_two_split_on_a_dome`).
fn dome_floor_step() -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let (r, xe) = (20.0_f64, 5.5_f64);
    let ze = (r * r - xe * xe).sqrt() - r;
    let profile = vec![
        Segment::arc(p(0.0, -r), p(0.0, 0.0), p(xe, ze), Sense::Reversed),
        Segment::line(p(xe, ze), p(xe, 7.0)),
        Segment::line(p(xe, 7.0), p(0.0, 7.0)),
        Segment::line(p(0.0, 7.0), p(0.0, 0.0)),
    ];
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    // local (x, z) at y = 7, extruded to y = 1
    let on = Frame::new(
        Point3::new(0.0, 7.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let notch = scx_make::extrude(
        &region,
        &on,
        Span::new(mm(0.0), mm(6.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &notch)
}

/// `a_three_two_corner_split_across_the_mixed_passes_builds` on a dome floor
/// (`dome_floor_step`): `K`, the step's floor edge on `y = 1` (an arc), rounded 0.3, so the
/// finished round is a torus; `Eu`, the cube's edge on the floor at `x = 5`, sharp; every
/// other edge 0.5. The 3x2 corner at `V = (5, 1, z)` falls across BL11's passes, which the
/// pin builds (its probe at 303f928276: 47 faces, valid; `K` 1 it refuses `NoRoom`). About
/// 230 s; `a_three_two_split_corner_on_a_torus_round_takes_the_second_pass` asserts the
/// same corner in under a second.
#[test]
#[ignore = "the whole step, about 230 s: CI's slow tier"]
fn a_three_two_corner_split_across_the_mixed_passes_on_a_torus_round_builds() {
    let pin = 889.582_871_428_769;
    let b = dome_floor_step();
    let z = |x: f64| (400.0 - x * x).sqrt() - 20.0;
    let kk = edge_at(&b, [2.5, 1.0, z(2.5)]).ok().unwrap();
    let eu = edge_at(&b, [5.0, 2.796_875, z(5.0)]).ok().unwrap();
    let rest: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
            e.id() != kk && e.id() != eu && !(fs.len() == 2 && fs[0] == fs[1])
        })
        .map(|e| e.id())
        .collect();
    let got = blend_body(
        &b,
        &[round(&rest, 0.5), round(&[kk], 0.3)],
        &BlendOptions::default(),
    );
    let done = got.unwrap_or_else(|e| panic!("{e:?}"));
    let doc = Document::default();
    let found = |scope| scx_check::check(&done, &mut PlainCx::new().cx(&doc), scope).unwrap();
    let f = found(scx_check::Scope::Import);
    assert_eq!(f.class, scx_check::Class::Solid);
    assert!(f.is_clean(), "{f:?}");
    // newly built: no finding in full; the pairs it leaves undecided (the patch against its
    // neighbours, and the other corners' as on the cylinder T's body on main) are not
    // findings
    let full = found(scx_check::Scope::Full);
    assert!(full.list.is_empty(), "{full:?}");
    assert_eq!(done.faces().count(), 47, "the pin's face count");
    let v = scx_volume(&done).unwrap();
    assert!((v - pin).abs() <= 1e-5 * pin, "{v} against the pin's {pin}");
}

/// Built as the pin builds it, newly built with no finding in full (the pairs it leaves
/// undecided are not findings): Solid, `faces` faces, within 1e-5 of the pin's `pin`.
fn split_corner_as_the_pin(done: &Brep, faces: usize, pin: f64) {
    let doc = Document::default();
    let found = |scope| scx_check::check(done, &mut PlainCx::new().cx(&doc), scope).unwrap();
    let f = found(scx_check::Scope::Import);
    assert_eq!(f.class, scx_check::Class::Solid);
    assert!(f.is_clean(), "{f:?}");
    let full = found(scx_check::Scope::Full);
    assert!(full.list.is_empty(), "{full:?}");
    assert_eq!(done.faces().count(), faces, "the pin's face count");
    let v = scx_volume(done).unwrap();
    assert!((v - pin).abs() <= 1e-5 * pin, "{v} against the pin's {pin}");
}

/// `a_three_two_corner_split_across_the_mixed_passes_on_a_torus_round_builds` with only the
/// rounds that make it: `K` 0.3; the wall's edge at `V`, `T`'s top edge, the top of the
/// step's end wall `x = 0` and `T`'s edge on it 0.5. The corner at `(0, 1, 5)` is Mixed, so
/// BL11 takes its passes, and the 3x2 corner at `V` falls across them as in the whole step.
/// The step's floor edge on `x = 0`, which the whole step rounds, is left sharp: its round
/// is most of that test's time. The pin (303f928276) builds 895.386212383963, 16 faces, valid.
#[test]
fn a_three_two_split_corner_on_a_torus_round_takes_the_second_pass() {
    let b = dome_floor_step();
    let z = |x: f64| (400.0 - x * x).sqrt() - 20.0;
    let kk = edge_at(&b, [2.5, 1.0, z(2.5)]).ok().unwrap();
    let rest: Vec<EdgeId> = [
        [5.0, 1.0, 2.0],
        [2.5, 1.0, 5.0],
        [0.0, 4.0, 5.0],
        [0.0, 1.0, 2.5],
    ]
    .iter()
    .map(|p| edge_at(&b, *p).ok().unwrap())
    .collect();
    let done = blend_body(
        &b,
        &[round(&rest, 0.5), round(&[kk], 0.3)],
        &BlendOptions::default(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    split_corner_as_the_pin(&done, 16, 895.386_212_383_963);
}

/// Row `PF1987`: the concave N x N corner on a NURBS `T`, a cubic Bezier wall from
/// `(5, -5.5)` to `(5, 5.5)` with inner points `(5 + bulge, -2)`, `(5 + bulge, 2)` extruded
/// along `z`, less the L-step as `curved_step`: the side interpolated in `T`'s own
/// parameters, as the pin's `calc_rail_rail_interpolation_with_solvers` (its probe at
/// 303f928276), composed with `T` exactly. It was refused `concave_nxn_faces`. The side's
/// distance from `T` is to the wall's Bezier by Newton from 64 samples (`on_curved_t`). The
/// bulge 2 with `K` 1.0 asserts scx's own volume (row `PF1716`, 1.16e-5 over the pin: the
/// corner face's interior); `K` 1.0 takes the WR-300 cubic, as the pin does.
#[test]
fn a_concave_nxn_corner_on_a_nurbs_face_takes_the_pins_route() {
    use CornerVolume::{Own, Pin};
    let p = Point2::new;
    // (the bulge, K, the volume)
    for (bulge, k, want) in [
        (0.8, 0.3, Pin(929.693_115_920_926)),
        (0.8, 1.0, Pin(930.770_850_683_616)),
        (2.0, 0.3, Pin(983.644_644_477_356)),
        (
            2.0,
            1.0,
            Own {
                scx: 984.897_302_706,
                pin: 984.884_482_061_615,
            },
        ),
    ] {
        let (c1, c2) = (p(5.0 + bulge, -2.0), p(5.0 + bulge, 2.0));
        let side = cubic_wall(bulge);
        let built = curved_side(&bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]), &side, k, 0.5);
        let done = built.unwrap_or_else(|e| panic!("{bulge} {k}: {e}"));
        let (b0, b3) = (p(5.0, -5.5), p(5.0, 5.5));
        let bez = |t: f64| {
            let s = 1.0 - t;
            let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            let x = w[0] * b0.x + w[1] * c1.x + w[2] * c2.x + w[3] * b3.x;
            let y = w[0] * b0.y + w[1] * c1.y + w[2] * c2.y + w[3] * b3.y;
            let dx =
                3.0 * (s * s * (c1.x - b0.x) + 2.0 * s * t * (c2.x - c1.x) + t * t * (b3.x - c2.x));
            let dy =
                3.0 * (s * s * (c1.y - b0.y) + 2.0 * s * t * (c2.y - c1.y) + t * t * (b3.y - c2.y));
            (p(x, y), (dx, dy))
        };
        let off = |q: Point3| {
            let at = p(q.x, q.y);
            let mut t = (0..=64)
                .map(|i| f64::from(i) / 64.0)
                .min_by(|a, b| bez(*a).0.distance(at).total_cmp(&bez(*b).0.distance(at)))
                .unwrap_or(0.5);
            // Newton on (B(t) - q) . B'(t) = 0, the derivative by a central difference
            let g = |t: f64| {
                let (b, (dx, dy)) = bez(t);
                (b.x - at.x) * dx + (b.y - at.y) * dy
            };
            for _ in 0..32 {
                let h = 1e-7;
                let d = (g(t + h) - g(t - h)) / (2.0 * h);
                if d == 0.0 {
                    break;
                }
                t = (t - g(t) / d).clamp(0.0, 1.0);
            }
            bez(t).0.distance(at)
        };
        on_curved_t(&done, &format!("nurbs {bulge} {k}"), want, &off);
    }
}

/// Row `PF7279` (first `PF1664`): the concave N x N corner on a sphere `T` (`sphere_step`):
/// `K`'s round goes first and the ball of the other rounds rolls round it, at the ball's
/// volume. The pin's probe (303f928276) builds a patch that is no ball's
/// (bug:pin-step-edge-on-a-curved-wall-not-rolled).
#[test]
fn a_concave_nxn_corner_on_a_sphere_is_the_rolled_ball() {
    use CornerVolume::Ball;
    // (radius of the sphere, K, the volume)
    for (rr, k, want) in [
        (
            20.0,
            0.3,
            Ball {
                truth: 861.737_598_538,
                pin: 861.735_168_886_786,
            },
        ),
        (
            20.0,
            1.0,
            Ball {
                truth: 862.708_377_970,
                pin: 862.733_400_428_521,
            },
        ),
        (
            12.0,
            0.3,
            Ball {
                truth: 838.790_038_470,
                pin: 838.787_142_237_680,
            },
        ),
        (
            12.0,
            1.0,
            Ball {
                truth: 839.757_767_235,
                pin: 839.779_235_853_533,
            },
        ),
        (
            8.0,
            0.3,
            Ball {
                truth: 805.259_304_480,
                pin: 805.255_789_652_348,
            },
        ),
    ] {
        let done = sphere_step(rr, k, 0.5).unwrap_or_else(|e| panic!("{rr} {k}: {e}"));
        let off = |p: Point3| ((p - Point3::new(5.0 - rr, 0.0, 0.0)).length() - rr).abs();
        on_curved_t(&done, &format!("sphere {rr} {k}"), want, &off);
    }
}

/// Row `PF1717`: the curved `T` of each kind the pin builds beside NURBS rounds: a cone about
/// `z` (radius `rr` at `z = 0`, slope `s`, the block 20 long in `x`), a torus about `z`
/// (major 12, minor 8, centre `z = tz`) and a torus about `y` (major 12, minor 8), each
/// through `x = 5` at the corner, less the L-step as `curved_step`.
fn turned_step(shape: &str, k: f64, r: f64) -> Result<Brep, String> {
    let cx = &mut PlainCx::new();
    let doc = Document::default();
    let (rr, s, tr, tm) = (20.0, 0.25, 12.0, 8.0);
    let c0 = 5.0 - tr - tm;
    let (blk, side) = match shape {
        "cone" => (
            bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
            scx_make::cone(
                &frame(5.0 - rr, 0.0, -6.0),
                [mm(rr + 6.0 * s), mm(rr - 6.0 * s)],
                mm(12.0),
                &mut cx.cx(&doc),
            )
            .map_err(|e| format!("{e:?}"))?
            .body,
        ),
        "torusz" => (
            bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            scx_make::torus(&frame(c0, 0.0, -1.0), mm(tr), mm(tm), &mut cx.cx(&doc))
                .map_err(|e| format!("{e:?}"))?
                .body,
        ),
        _ => (
            bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            scx_make::torus(
                &Frame::new(
                    Point3::new(c0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                mm(tr),
                mm(tm),
                &mut cx.cx(&doc),
            )
            .map_err(|e| format!("{e:?}"))?
            .body,
        ),
    };
    curved_side(&blk, &side, k, r)
}

/// Row `PF1717`: the concave N x N corner on a cone or torus `T` (`turned_step`), as the pin
/// builds it (its probe at 303f928276, through `calc_rail_rail_interpolation_with_solvers`;
/// `on_curved_t`). A round beside `T` is a net round there (plane `y = 1` x cone, a
/// hyperbola; plane x torus, a spiric curve; on the torus about `y` the plane `z = 0`
/// through its axis, a meridian), whose NURBS rail stopped the corner at `Crossing`. The tori
/// are the rolled ball, at its volume, as the sphere (row `PF7279`); the cone keeps the
/// one-pass patch, whose own volume `K` 1.0 asserts (row `PF7525`).
#[test]
fn a_concave_nxn_corner_beside_a_net_round_takes_the_pins_route() {
    use CornerVolume::{Ball, Own, Pin};
    let (c0, rr, s) = (5.0 - 12.0 - 8.0, 20.0, 0.25);
    type Off = fn(Point3, f64, f64, f64) -> f64;
    let cone: Off = |p, _, rr, s| ((p.x - (5.0 - rr)).hypot(p.y) - (rr - s * p.z)).abs();
    let torusz: Off = |p, c0, _, _| (((p.x - c0).hypot(p.y) - 12.0).hypot(p.z + 1.0) - 8.0).abs();
    let torusy: Off = |p, c0, _, _| (((p.x - c0).hypot(p.z) - 12.0).hypot(p.y) - 8.0).abs();
    let own = |scx, pin| Own { scx, pin };
    let ball = |truth, pin| Ball { truth, pin };
    // (T, K, the volume, T's distance)
    for (shape, k, want, off) in [
        ("cone", 0.3, Pin(890.709_315_361_820), cone),
        ("cone", 1.0, own(891.705_563_226, 891.694_916_309_750), cone),
        (
            "torusz",
            0.3,
            ball(834.927_144_740, 834.924_045_816_211),
            torusz,
        ),
        (
            "torusz",
            1.0,
            ball(835.881_109_503, 835.901_203_587_074),
            torusz,
        ),
        (
            "torusy",
            0.3,
            ball(835.910_864_443, 835.907_853_177_272),
            torusy,
        ),
        (
            "torusy",
            1.0,
            ball(836.872_686_041, 836.893_554_950_153),
            torusy,
        ),
    ] {
        let done = turned_step(shape, k, 0.5).unwrap_or_else(|e| panic!("{shape} {k}: {e}"));
        on_curved_t(&done, &format!("{shape} {k}"), want, &|p| off(p, c0, rr, s));
    }
}

/// Row `PF1663`: walls leaning out (lean -25 about `(1, -1, 0)` or `(1, -3, 0)`, or -20 with
/// rest `r = 1`) put a mate on `T` past `V` along its rail. The side on `T` leaves each mate the way its
/// rail's run goes into its corner end, as the pin's `calc_rail_rail_interpolation` takes the
/// incoming rail tangent; scx turned it toward `V`, which reversed it there (a conic of negative
/// weight: `concave_nxn_patch` `Table`; a side that folded back: `Finish` `SidesDisagree`; the
/// side not the pin's and a fill that folded: a check finding about `x`).
/// Built, a solid with no findings, near the pin's volume (the corner face's interior is not
/// the pin's; with `r` 1 main already sits 7.6e-5 off the pin about `(1, -3, 0)`).
#[test]
fn a_concave_nxn_corner_whose_mate_lies_past_the_vertex_builds() {
    // (lean, axis, K, rest, the pin's volume, relative bound)
    for (th, ax, k, r, pin, rel) in [
        (-25.0, -1.0, 0.2, 0.5, 759.767_913_926_005, 2e-5),
        (-25.0, -3.0, 0.2, 0.5, 773.811_178_188_267, 2e-5),
        (-20.0, -1.0, 0.1, 1.0, 768.775_183_094_849, 1e-4),
        (-25.0, 0.0, 0.2, 0.5, 797.059_030_342_390, 2e-5),
    ] {
        let done = leaning_step(th, ax, k, r, round).unwrap_or_else(|e| panic!("{th} {ax}: {e}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{th} {ax}");
        assert!(f.is_clean(), "{th} {ax}: {f:?}");
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= rel * pin,
            "{th} {ax}: {v} against the pin's {pin}"
        );
    }
}

/// Row `PF2004`: the 3x2 corner at `V = (x_A, 1, 0)` where `Eu`, the wall's meeting with
/// the floor, is the cubic Bezier wall's traced curve (a NURBS fit that ends at `V`). The
/// pin continues it past `V` by the faces' surfaces' intersection
/// (`calc_edge_on_extended_edge_with_surfaces`, its `OnExtendEdge`); scx traces the same
/// meeting through `V` ([`scx_ssi::general::intersect`]) and takes the side `fv2`-`fv0` and
/// its pcurves from that branch. It was refused `mixed_3x2_unblended_not_line`. Only `K`
/// (radius `k`) and `A` (0.5) are rounded; the pin's volumes are its probe's at 303f928276
/// (12 faces each), and the plane wall (bulge 0, a line `Eu`) is the control.
#[test]
fn a_three_two_corner_on_a_free_form_unblended_edge_takes_the_pins_route() {
    // (the bulge, A's x at y = 1, K, the pin's volume)
    for (bulge, xa, k, pin) in [
        (0.0, 5.0, 0.3, 899.829_875_287_140),
        (0.0, 5.0, 1.0, 900.792_383_305_231),
        (0.8, 5.581_010_334_772_289, 0.3, 935.711_758_334_224),
        (0.8, 5.581_010_334_772_289, 1.0, 936.786_014_566_214),
        (2.0, 6.452_525_836_930_723, 0.3, 989.533_480_471_984),
        (2.0, 6.452_525_836_930_723, 1.0, 990.773_620_353_932),
    ] {
        let b = op(
            &bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
            &cubic_wall(bulge),
            BooleanOp::Intersect,
        );
        let b = minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]));
        let kk = edge_at(&b, [2.5, 1.0, 0.0]).ok().unwrap();
        let a = edge_at(&b, [xa, 1.0, 2.5]).ok().unwrap();
        let done = blend_body(
            &b,
            &[round(&[a], 0.5), round(&[kk], k)],
            &BlendOptions::default(),
        )
        .unwrap_or_else(|e| panic!("{bulge} {k}: {e:?}"));
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let f = scx_check::check(&done, &mut cx.cx(&doc), scx_check::Scope::Import).unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{bulge} {k}");
        assert!(f.is_clean(), "{bulge} {k}: {f:?}");
        assert_eq!(done.faces().count(), 12, "{bulge} {k}");
        let v = scx_volume(&done).unwrap();
        // scx within 1.8e-7 of the pin on every body
        assert!(
            (v - pin).abs() <= 1e-6 * pin,
            "{bulge} {k}: {v} against the pin's {pin}"
        );
    }
}

/// The block `[-5, 15] x [-5, 5] x [-5, 5]` cut by a wall `scx_taper::extrude` drafts by
/// `draft` (its `Tangent` corners) from the profile of the line `(-10, -8)-(5, -8)`, the cubic
/// to `(5, 8)` that bulges `bulge` past `x = 5` and leaves both lines tangent, and the lines on
/// to `(-10, 12)` and back, less the L-step `[0, 30] x [1, 7] x [0, 6]`.
fn step_by_drafted_spline(draft: f64, bulge: f64) -> Brep {
    let p = Point2::new;
    let s = 241f64.sqrt();
    let profile = vec![
        Segment::line(p(-10.0, -8.0), p(5.0, -8.0)),
        Segment::Cubic {
            start: p(5.0, -8.0),
            c1: p(5.0 + bulge, -8.0),
            c2: p(5.0 + bulge * 15.0 / s, 8.0 - bulge * 4.0 / s),
            end: p(5.0, 8.0),
        },
        Segment::line(p(5.0, 8.0), p(-10.0, 12.0)),
        Segment::line(p(-10.0, 12.0), p(-10.0, -8.0)),
    ];
    let doc = Document::default();
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let wall = scx_taper::extrude(
        &region,
        &frame(0.0, 0.0, -6.0),
        Span::new(mm(0.0), mm(12.0)),
        scx_taper::Taper::new(draft, scx_taper::Corner::Tangent),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = op(
        &bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
        &wall,
        BooleanOp::Intersect,
    );
    minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]))
}

/// The step's three concave edges at its inner corner `(0, 1, 0)` rounded, the two along `y`
/// and `z` 0.5 and `K` (along `x`, from the corner to the drafted spline wall) `k`, as the
/// pin builds them (its probe at ba1011fe0d, same profile and draft, `DraftCorner::Tangent`;
/// its check valid). The corner is two equal rounds and a third of another radius, all
/// concave, so the pin (#26824, row PF2160) and scx build `K` first and the pair in a second
/// pass: 13 faces (the pin at 303f928276 set the corner back in one pass, 18). `K`'s far end is a vertex the boolean placed on the spline wall, off
/// `K`'s line by its accuracy (9.5e-9 at draft -0.05): the setback directions at the corner
/// are the lines' own, not the chords to the far vertices, as the pin's `sm_SbAwayFrom` (row
/// PF2044)
/// (main refused `Fill { Planar(NotCertified) }` at the corner, the chord tilting `K`'s round
/// off the planes). `K`'s round leaves across the wall's edge: a drafted wall at draft 0 is
/// procedural (row PF2016; main refused `Trace { Procedural }`).
#[test]
fn a_step_corner_beside_a_drafted_spline_wall_is_set_back_along_its_lines() {
    // (draft, bulge, K, the pin's volume). At `K` 0.3 the pair's round goes past `K`'s, a
    // tighter corner: the pin's 1033.283532830 less the 1.41554e-4 its patch there leaves over
    // the ball rolled (row PF7558, docs/12 `pin-tight-corner-not-a-ball`)
    for (draft, bulge, k, pin) in [
        (-0.05, 2.0, 0.3, 1_033.283_391_276_564),
        (-0.05, 2.0, 1.0, 1_034.586_792_898_896),
        (-0.05, 0.0, 1.0, 923.108_191_907_046),
        (0.0, 2.0, 1.0, 1_012.955_408_646_423),
    ] {
        let at = format!("draft {draft} bulge {bulge} K {k}");
        let b = step_by_drafted_spline(draft, bulge);
        let edge = |q: [f64; 3]| edge_at(&b, q).ok().unwrap();
        let (ey, ez, kk) = (
            edge([0.0, 3.0, 0.0]),
            edge([0.0, 1.0, 2.5]),
            edge([2.5, 1.0, 0.0]),
        );
        let done = blend_body(
            &b,
            &[round(&[ey, ez], 0.5), round(&[kk], k)],
            &BlendOptions::default(),
        )
        .unwrap_or_else(|e| panic!("{at}: {:?}", e.map(|e| format!("{e:?}"))));
        let doc = Document::default();
        let f = scx_check::check(
            &done,
            &mut PlainCx::new().cx(&doc),
            scx_check::Scope::Import,
        )
        .unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{at}");
        // no finding. On the spline wall the check leaves radial orders undecided (an
        // enclosure too wide to order the faces at an edge): six at the unblended body's
        // wall edges, one or two more where `K`'s round meets the wall; and at draft -0.05,
        // `K` 1 the rail of `K`'s round on the wall, its pcurve's gap bracketed to 1.00028e-5
        // against the allowance 1e-5. The pin's check calls these bodies valid
        assert!(f.list.is_empty(), "{at}: {f:?}");
        assert!(
            f.undecided.iter().all(|u| matches!(
                u,
                scx_check::Undecided::RadialOrder { .. }
                    | scx_check::Undecided::PcurveOffEdge { .. }
            )),
            "{at}: {f:?}"
        );
        assert_eq!(done.faces().count(), 13, "{at}: the pin's 13 faces");
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{at}: {v} against the pin's {pin}"
        );
    }
}

/// [`step_by_drafted_spline`] with every edge rounded 0.5 and `K` `k`: `K`'s wall end is a
/// concave N x N corner whose `T` is the procedural drafted wall (row PF2045; main refused
/// `ConcaveNxN { step: Faces }`). The side on the wall is built in the wall's own parameters
/// through its definition's certified fit over the corner's window (bound 7.8e-12 at draft
/// -0.05 `K` 1, 4.5e-13 at draft 0, far inside the tolerance the contact is held to). The pin
/// builds both (its probe at 303f928276, `DraftCorner::Tangent`, check valid); the volumes
/// differ by the corner faces' interiors (the pin lifts its side by a fit and fills the corner
/// its own way: row PF1716), within 5e-6 relative.
#[test]
fn a_concave_corner_on_a_drafted_spline_wall_is_built_in_its_own_parameters() {
    // (draft, K, the pin's volume)
    for (draft, k, pin) in [
        (-0.05, 1.0, 1_027.464_322_703_335),
        (0.0, 0.3, 1_004.612_378_459_868),
    ] {
        let at = format!("draft {draft} K {k}");
        let b = step_by_drafted_spline(draft, 2.0);
        let kk = edge_at(&b, [2.5, 1.0, 0.0]).ok().unwrap();
        // every other edge but the wall's seam (a face on both sides)
        let rest: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
                e.id() != kk && !(fs.len() == 2 && fs[0] == fs[1])
            })
            .map(|e| e.id())
            .collect();
        let built = blend_body(
            &b,
            &[round(&rest, 0.5), round(&[kk], k)],
            &BlendOptions::default(),
        );
        let done = built.unwrap_or_else(|e| panic!("{at}: {:?}", e.map(|e| format!("{e:?}"))));
        let doc = Document::default();
        let f = scx_check::check(
            &done,
            &mut PlainCx::new().cx(&doc),
            scx_check::Scope::Import,
        )
        .unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{at}");
        // no finding; the spline wall's radial orders are left undecided, as on the step above
        assert!(f.list.is_empty(), "{at}: {f:?}");
        assert!(
            f.undecided.iter().all(|u| matches!(
                u,
                scx_check::Undecided::RadialOrder { .. }
                    | scx_check::Undecided::PcurveOffEdge { .. }
            )),
            "{at}: {f:?}"
        );
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 5e-6 * pin,
            "{at}: {v} against the pin's {pin}"
        );
    }
}

/// The 10 cube about the origin less an L-step whose floor is the plane `z = 0` from `y = 1`
/// on and whose wall `T` is the cylinder about the vertical line `x = 0, y = yc`, of radius
/// `r`, through `(0, 1, 0)`, from `x = 0` on.
fn upright_cylinder_step(yc: f64, r: f64) -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let xe = 5.5_f64;
    let wall = |x: f64| {
        if yc > 0.0 {
            yc - (r * r - x * x).sqrt()
        } else {
            yc + (r * r - x * x).sqrt()
        }
    };
    let sense = if yc > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let profile = vec![
        Segment::arc(p(0.0, yc), p(0.0, 1.0), p(xe, wall(xe)), sense),
        Segment::line(p(xe, wall(xe)), p(xe, 7.0)),
        Segment::line(p(xe, 7.0), p(0.0, 7.0)),
        Segment::line(p(0.0, 7.0), p(0.0, 1.0)),
    ];
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let notch = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(6.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &notch)
}

/// The 3x2 corner split across BL11's passes with an upright cylinder `T`
/// (`upright_cylinder_step` about `(0, -19)`, r 20): `K`, the step's floor edge on `T` (a
/// circle about the cylinder's axis), rounded 0.3, so the finished round is a torus about
/// `T`'s axis; `Eu` sharp; every other edge 0.5. The convex round's rail on `T` (a ruling)
/// meets the finished round's rail (a circle) where the ruling crosses the circle's plane.
/// The pin (303f928276) builds 888.674999189786, 47 faces, valid; `K` 1 it refuses
/// `NoRoom` (scx refuses it too, a planar fill not certified). About 230 s;
/// `a_three_two_split_corner_on_an_upright_cylinder_takes_the_second_pass` asserts the same
/// corner in under a second.
#[test]
#[ignore = "the whole step, about 230 s: CI's slow tier"]
fn a_three_two_corner_split_across_the_mixed_passes_on_an_upright_cylinder_builds() {
    let b = upright_cylinder_step(-19.0, 20.0);
    let wall = |x: f64| -19.0 + (400.0 - x * x).sqrt();
    let kk = edge_at(&b, [2.5, wall(2.5), 0.0]).ok().unwrap();
    let eu = edge_at(&b, [5.0, 3.3, 0.0]).ok().unwrap();
    let rest: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
            e.id() != kk && e.id() != eu && !(fs.len() == 2 && fs[0] == fs[1])
        })
        .map(|e| e.id())
        .collect();
    let done = blend_body(
        &b,
        &[round(&rest, 0.5), round(&[kk], 0.3)],
        &BlendOptions::default(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    split_corner_as_the_pin(&done, 47, 888.674_999_189_786);
}

/// `a_three_two_corner_split_across_the_mixed_passes_on_an_upright_cylinder_builds` with
/// only the rounds that make it: `K` 0.3; the wall's edge at `V`, `T`'s top edge, the top
/// of the step's end wall `x = 0`, `T`'s edge on it and the cube's top edge at `x = 5` 0.5
/// (without that last one: `a_three_two_split_corner_with_the_cube_s_top_edge_sharp_builds`).
/// The pin (303f928276) builds 894.187172929939, 18 faces, valid.
#[test]
fn a_three_two_split_corner_on_an_upright_cylinder_takes_the_second_pass() {
    let b = upright_cylinder_step(-19.0, 20.0);
    let wall = |x: f64| -19.0 + (400.0 - x * x).sqrt();
    let kk = edge_at(&b, [2.5, wall(2.5), 0.0]).ok().unwrap();
    let rest: Vec<EdgeId> = [
        [5.0, wall(5.0), 2.0],
        [2.5, wall(2.5), 5.0],
        [0.0, 4.0, 5.0],
        [0.0, 1.0, 2.5],
        [5.0, -2.0, 5.0],
    ]
    .iter()
    .map(|p| edge_at(&b, *p).ok().unwrap())
    .collect();
    let done = blend_body(
        &b,
        &[round(&rest, 0.5), round(&[kk], 0.3)],
        &BlendOptions::default(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    split_corner_as_the_pin(&done, 18, 894.187_172_929_939);
}

/// Row `PF2207`: `a_three_two_split_corner_on_an_upright_cylinder_takes_the_second_pass` with
/// the cube's top edge at `x = 5` left sharp. The wall edge at `V` runs from the 3x2 corner
/// at `V`, where in the second pass its rail on `T` meets the finished round's smooth seam
/// with no certified crossing (the corner's, unsettled), to the top corner, now a mitre of
/// its round and `T`'s top round. The overflow is at the open end alone: the top corner, whose
/// crossings are read, is not refused for it. The pin (303f928276) builds 894.466910412561,
/// 16 faces, valid.
#[test]
fn a_three_two_split_corner_with_the_cube_s_top_edge_sharp_builds() {
    let b = upright_cylinder_step(-19.0, 20.0);
    let wall = |x: f64| -19.0 + (400.0 - x * x).sqrt();
    let kk = edge_at(&b, [2.5, wall(2.5), 0.0]).ok().unwrap();
    let rest: Vec<EdgeId> = [
        [5.0, wall(5.0), 2.0],
        [2.5, wall(2.5), 5.0],
        [0.0, 4.0, 5.0],
        [0.0, 1.0, 2.5],
    ]
    .iter()
    .map(|p| edge_at(&b, *p).ok().unwrap())
    .collect();
    let done = blend_body(
        &b,
        &[round(&rest, 0.5), round(&[kk], 0.3)],
        &BlendOptions::default(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    split_corner_as_the_pin(&done, 16, 894.466_910_412_561);
}

/// Row `PF2424`: the probe body of blend-rails-3, only `A`, `B` and `K` rounded (`ra`, `rb`,
/// `rk`). `notch`: `box_diff_cyl`'s block `[-5, 5]^3` less the octant `[0, 6]^3`, `T` its top
/// `z = 5`, `A` along `x` and `B` along `y` there, `K` the notch's upright edge. `curved` /
/// `sphere`: `curved_step` / `sphere_step`'s body (side radius `rr`), `A` the side's edge
/// on `y = 1`, `B` its edge on `z = 0`, `K` the step's edge along `x`.
fn three_rounds(shape: &str, rr: f64, [ra, rb, rk]: [f64; 3]) -> Result<Brep, String> {
    let b0 = bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]);
    let (b, ends) = if shape == "notch" {
        let b = minus(&b0, &bx([0.0, 0.0, 0.0], [6.0, 6.0, 6.0]));
        (b, [[2.5, 0.0, 5.0], [0.0, 2.5, 5.0], [0.0, 0.0, 2.5]])
    } else {
        let sphere = shape == "sphere";
        let side = if sphere {
            scx_make::sphere(
                &frame(5.0 - rr, 0.0, 0.0),
                mm(rr),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .map_err(|e| format!("{e:?}"))?
            .body
        } else {
            cyl([5.0 - rr, 0.0, -6.0], rr, 12.0)
        };
        let b = minus(
            &op(&b0, &side, BooleanOp::Intersect),
            &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]),
        );
        let x =
            |y: f64, z: f64| 5.0 - rr + (rr * rr - y * y - if sphere { z * z } else { 0.0 }).sqrt();
        (
            b,
            [
                [x(1.0, 2.5), 1.0, 2.5],
                [x(3.0, 0.0), 3.0, 0.0],
                [2.5, 1.0, 0.0],
            ],
        )
    };
    let mut asks = Vec::with_capacity(3);
    for (p, r) in ends.into_iter().zip([ra, rb, rk]) {
        let e = edge_at(&b, p).map_err(|e| format!("{e:?}"))?;
        asks.push(round(&[e], r));
    }
    blend_body(&b, &asks, &BlendOptions::default())
        .map_err(|e| format!("{:?}", e.map(|e| format!("{e:?}"))))
}

/// Row `PF2424`: two convex rounds of different radii (`A` 0.1, `B` 2) about a concave round
/// `K` (0.05) at a vertex where every edge is rounded: the pin's one call fills the corner as
/// its concave N x N corner, so the gate sends it there up front, and on rails of two sizes
/// the corner face is the pin's fill (the exact fill bulged: face area 3.7 against the pin's
/// 1.14 on the same four sides, ruling 12-09; PF2448 holds its fix). It was refused at a smooth
/// vertex of BL11's second pass on the curved sides, and built by BL32's wrap on the plane
/// notch at 870.742943367315. A solid with no findings, within `2e-5` of the pin's volume
/// (ba1011fe0d probe; the corner face's interior is not the pin's): cylinder 20 +1.25e-5, 8
/// +6.2e-6, sphere 20 +1.72e-5, notch +6.1e-6. With `A` and `B` one radius (notch 0.5) the
/// exact fill stays, at the pin's volume.
#[test]
fn two_convex_rounds_of_two_radii_about_a_concave_round_take_the_pins_fill() {
    for (shape, rr, radii, pin) in [
        ("curved", 20.0, [0.1, 2.0, 0.05], 880.719_247_150_380),
        ("curved", 8.0, [0.1, 2.0, 0.05], 854.370_573_169_510),
        ("sphere", 20.0, [0.1, 2.0, 0.05], 863.087_092_697_789),
        ("notch", 0.0, [0.1, 2.0, 0.05], 870.715_356_365_052),
        ("notch", 0.0, [0.5, 0.5, 0.5], 874.733_849_142_708),
    ] {
        let at = format!("{shape} {rr} {radii:?}");
        let done = three_rounds(shape, rr, radii).unwrap_or_else(|e| panic!("{at}: {e}"));
        let doc = Document::default();
        let f = scx_check::check(
            &done,
            &mut PlainCx::new().cx(&doc),
            scx_check::Scope::Import,
        )
        .unwrap();
        assert_eq!(f.class, scx_check::Class::Solid, "{at}");
        assert!(f.is_clean(), "{at}: {f:?}");
        let v = scx_volume(&done).unwrap();
        assert!(
            (v - pin).abs() <= 2e-5 * pin,
            "{at}: {v} against the pin's {pin}"
        );
    }
}

/// Row `PF2442`: the pin's convex N x N corner (one convexity, every edge there blended), two
/// rounds 0.5 and a chamfer 0.3 meeting square: the L-step's inner corner at `x = 0` (`K`
/// along `x` at `y = 1, z = 0`, the step's edges along `y` and `z`), on a plane side and on
/// `curved_step`'s cylinder sides (the corner is the same: its faces are the step's planes),
/// and the block's outer corner `(5, 5, 5)`. Was the setback fill (a chord among rounds,
/// `SetbackWhy::Section`), 18 faces to the pin's 14 on the curved step and 5.925e-2 over the
/// pin. The truth: the rounds and the chamfer are exact up to their rails' crossings, so a
/// corner face through the three crossings adds (or, outside, removes) at least the union of
/// the three blends run on to the walls and at most that union filled to the plane through
/// the crossings (closed form outside the corner's box `0.5` on a side, a quadrature inside
/// it to 1e-6: 900.682360 and 900.717888 on the plane step, removal 998.502485 and 998.466957
/// on the block). The setback fill's 900.7463 lay outside; the pin's 900.687065 and scx's
/// lie inside. scx is Full-clean and 8.0e-4 under the pin's volume on every body (the
/// patches' interiors differ: scx blends the exact rational ribs, the pin fitted ones), within
/// 1e-6 of it relative; its face count is the pin's but on the curved step, where the pin
/// splits a side face the corner does not touch (14).
#[test]
fn a_chamfer_among_rounds_at_a_one_bend_corner_is_the_pins_three_sided_patch() {
    let plane_step = || {
        minus(
            &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]),
        )
    };
    let curved = |rr: f64| {
        let b = op(
            &bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            &cyl([5.0 - rr, 0.0, -6.0], rr, 12.0),
            BooleanOp::Intersect,
        );
        minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]))
    };
    // (what, body, its three edges' points (rounds, rounds, chamfer), the pin's volume and
    // faces, the truth's bounds)
    type Case = (
        &'static str,
        Brep,
        [[f64; 3]; 3],
        f64,
        usize,
        Option<[f64; 2]>,
    );
    let cases: [Case; 4] = [
        (
            "step",
            plane_step(),
            [[0.0, 3.0, 0.0], [0.0, 1.0, 2.5], [2.5, 1.0, 0.0]],
            900.687_064_798_171,
            13,
            Some([900.682_36, 900.717_888]),
        ),
        (
            "cylinder 20",
            curved(20.0),
            [[0.0, 3.0, 0.0], [0.0, 1.0, 2.5], [2.5, 1.0, 0.0]],
            884.869_157_400_370,
            13,
            None,
        ),
        (
            "cylinder 8",
            curved(8.0),
            [[0.0, 3.0, 0.0], [0.0, 1.0, 2.5], [2.5, 1.0, 0.0]],
            858.829_779_521_959,
            13,
            None,
        ),
        (
            "block",
            bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]),
            [[5.0, 5.0, 0.0], [5.0, 0.0, 5.0], [0.0, 5.0, 5.0]],
            998.497_760_026_391,
            10,
            Some([998.466_956, 998.502_486]),
        ),
    ];
    for (at, b, [p0, p1, pk], pin, faces, truth) in cases {
        let (e0, e1, ek) = (
            edge_at(&b, p0).unwrap(),
            edge_at(&b, p1).unwrap(),
            edge_at(&b, pk).unwrap(),
        );
        let done = blend_body(
            &b,
            &[round(&[e0, e1], 0.5), chamfer(&[ek], 0.3)],
            &BlendOptions::default(),
        )
        .unwrap_or_else(|e| panic!("{at}: {:?}", e.map(|e| format!("{e:?}"))));
        let doc = Document::default();
        let full =
            scx_check::check(&done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert_eq!(full.class, scx_check::Class::Solid, "{at}");
        assert!(full.list.is_empty(), "{at}: {full:?}");
        let v = scx_volume(&done).unwrap();
        assert_eq!(done.faces().count(), faces, "{at}");
        assert!(
            (v - pin).abs() <= 1e-6 * pin,
            "{at}: {v} against the pin's {pin}"
        );
        if let Some([lo, hi]) = truth {
            assert!(v >= lo && v <= hi, "{at}: {v} outside [{lo}, {hi}]");
        }
    }
}

/// The cubic wall (`cubic_wall`) with its cubic face offset outward by `d`
/// (`scx_offset::offset_faces`): a procedural offset `T` in scx. The pin's offset of a
/// B-spline face is a B-spline, so the pin's `T` there is a NURBS face.
fn offset_wall(bulge: f64, d: f64) -> Brep {
    let wall = cubic_wall(bulge);
    let side = wall
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.start().point()))
                .all(|p| p.x > 4.9)
        })
        .map(|f| f.id())
        .unwrap();
    let doc = Document::default();
    scx_offset::offset_faces(
        &wall,
        &[(side, mm(d))],
        scx_offset::Join::Extend,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The square `x` in `[-10, 5]`, `y` in `[-8, 8]` at `z = -6` swept up `z` by 12 with twist
/// `tw` (`scx_make::sweep`): its side walls are procedural sweeps in scx (B-splines in the
/// pin).
fn twisted_wall(tw: f64) -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let profile = vec![
        Segment::line(p(-10.0, -8.0), p(5.0, -8.0)),
        Segment::line(p(5.0, -8.0), p(5.0, 8.0)),
        Segment::line(p(5.0, 8.0), p(-10.0, 8.0)),
        Segment::line(p(-10.0, 8.0), p(-10.0, -8.0)),
    ];
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let path = scx_make::Path::new(
        &[scx_make::Piece::Line {
            from: Point3::new(0.0, 0.0, -6.0),
            to: Point3::new(0.0, 0.0, 6.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let shape = scx_make::Shape {
        twist: tw,
        ..scx_make::Shape::PLAIN
    };
    scx_make::sweep(
        &region,
        &frame(0.0, 0.0, -6.0),
        &path,
        &scx_make::PathFrame::Shaped(shape),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// `done` is a solid with no findings at the import scope and its volume is within `rel`
/// (relative) of `want`.
fn clean_solid_near(done: &Brep, at: &str, want: f64, rel: f64) {
    let doc = Document::default();
    let f = scx_check::check(done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Import).unwrap();
    assert_eq!(f.class, scx_check::Class::Solid, "{at}");
    assert!(f.is_clean(), "{at}: {f:?}");
    let v = scx_volume(done).unwrap();
    assert!((v - want).abs() <= rel * want, "{at}: {v} against {want}");
}

/// Row `PF2536`: `done` has no `TrimShape` finding under `Scope::Full`. The twisted sweep's
/// rail on `T` (edge 75, face 13) was marched from its edge's middle, one unit in the last
/// place off a knot of the spine: a first span one unit long (a trim with no speed there) and
/// about 45 spans doubling from it (radius readings of 6e-13), both found. Its march starts
/// on the knot now.
fn no_trim_findings(done: &Brep, at: &str) {
    let doc = Document::default();
    let f = scx_check::check(done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    let trims: Vec<_> = f
        .list
        .iter()
        .filter(|x| matches!(x, scx_check::Finding::TrimShape { .. }))
        .collect();
    assert!(trims.is_empty(), "{at}: {trims:?}");
}

/// Row `PF1664` close-out (blend-rails-6): the concave N x N corner on an offset `T`, the
/// `curved_step` L-step cut into the block `[-5, 15] x [-5, 5]^2` against `offset_wall(0.8,
/// 0.5)`. scx builds through `OwnChart::procedural` (the offset's certified fit over the
/// corner's window); the pin builds on its B-spline offset (probe at ba1011fe0d), whose
/// own check finds `K` 0.3 invalid. Both volumes within `1e-5` of the pin's (4.2e-6, 5.9e-6).
#[test]
fn a_concave_nxn_corner_on_an_offset_face_matches_the_pins_volume() {
    for (k, pin) in [(0.3, 969.800_956_686_176), (1.0, 970.976_603_514_265)] {
        let done = curved_side(
            &bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
            &offset_wall(0.8, 0.5),
            k,
            0.5,
        )
        .unwrap_or_else(|e| panic!("offset {k}: {e}"));
        clean_solid_near(&done, &format!("offset {k}"), pin, 1e-5);
    }
}

/// The largest angle between the two faces of an edge of `done` with an end where `near` holds,
/// at 99 points of each, and how many such edges there are: the joins of a corner that is no one
/// face, among themselves and to their neighbours, along each to its other end (row `PF7279`).
fn joins(done: &Brep, near: &dyn Fn(Point3) -> bool) -> (f64, usize) {
    let (mut worst, mut edges) = (0.0_f64, 0);
    for e in done.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |i: i32| {
            curve.point(interval.min() + (interval.max() - interval.min()) * f64::from(i) / 100.0)
        };
        if !near(at(0)) && !near(at(100)) {
            continue;
        }
        edges += 1;
        for i in 1..=99 {
            let p = at(i);
            let n: Vec<Vec3> = e
                .uses()
                .map(|u| {
                    let face = u.face();
                    let s = face.surface();
                    let uv = s
                        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .into_foot()
                        .at;
                    s.normal(uv, [scx_nurbs::Approach::Below; 2])
                        .unwrap()
                        .as_vec()
                })
                .collect();
            assert_eq!(n.len(), 2, "an edge of two faces at {p:?}");
            worst = worst.max(n[0].cross(n[1]).length().min(1.0).asin());
        }
    }
    (worst, edges)
}

/// [`joins`] of the rolled corner on the twisted wall, where `near` holds: smooth to `1e-6` rad
/// (measured 1.4e-7), and to `1e-4` under Sample, whose rounds are fits (1.0e-5). The pin's fill
/// kinks by 2.7e-4 and 4.4e-4 there (docs/12 `concave-nxn-fitted-t-fill-seam`).
fn smooth_joins(done: &Brep, at: &str, near: &dyn Fn(Point3) -> bool) {
    let (worst, edges) = joins(done, near);
    let within = if crate::proofs::proofs().defers() {
        1e-4
    } else {
        1e-6
    };
    assert!(edges >= 9, "{at}: {edges} edges at the corner");
    assert!(worst < within, "{at}: seam angle {worst:.3e}");
}

/// How near its truth a rolled body on the twisted wall is asked to be, as a share of it: under
/// Sample a round's fit moves the body by its tolerance over the strip (3e-5 mm3).
fn rolled_share() -> f64 {
    if crate::proofs::proofs().defers() {
        3e-5 / 850.0
    } else {
        1e-9
    }
}

/// The `Full` check lists nothing on `done`: every face, seam and pair of the rolled corner, which
/// has no one corner face to look at (row `PF7279`).
fn nothing_found_in_full(done: &Brep, at: &str) {
    let doc = Document::default();
    let f = scx_check::check(done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(f.list.is_empty(), "{at}: {:?}", f.list);
}

/// Row `PF1664` close-out (blend-rails-6): the concave N x N corner on a twisted sweep `T`
/// (`twisted_wall(0.1)`) with `K` 1.0 is the rolled ball, at its volume from outside the kernel
/// (row `PF7279`). The pin's 899.349563507793 (probe at ba1011fe0d) fails the pin's own check.
#[test]
fn a_concave_nxn_corner_on_a_twisted_sweep_face_builds_at_k_1() {
    let done = curved_side(
        &bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
        &twisted_wall(0.1),
        1.0,
        0.5,
    )
    .unwrap_or_else(|e| panic!("sweep 1.0: {e}"));
    clean_solid_near(&done, "sweep 1.0", 899.296_316_285, rolled_share());
    no_trim_findings(&done, "sweep 1.0");
    let near = |p: Point3| p.x > 2.0 && (0.0..3.5).contains(&p.y) && (-1.0..2.5).contains(&p.z);
    smooth_joins(&done, "sweep 1.0", &near);
}

/// Row `PF2526`: the twisted sweep `T` with `K` 0.3. The pin builds 898.330385663955 (valid;
/// probe at ba1011fe0d). scx refused it at the corner's twists (`TwistsIncompatible`,
/// residual 3.4e-7 against the bar 7.0e-8): a cubic window image of `T` held its `S_uu` to
/// only 6.6e-6. On the quintic window image the twists agree to 2e-12. The exact fill
/// built a clean solid, G1 to every side. Since row `PF7279` `K`'s round goes first and the
/// volume is the rolled ball's, from outside the kernel, 2.0e-6 of it over the pin's.
#[test]
fn pf2526_a_concave_nxn_corner_on_a_twisted_sweep_face_at_k_0_3_builds() {
    let done = curved_side(
        &bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]),
        &twisted_wall(0.1),
        0.3,
        0.5,
    )
    .unwrap_or_else(|e| panic!("sweep 0.3: {e}"));
    clean_solid_near(&done, "sweep 0.3", 898.332_177_987, rolled_share());
    no_trim_findings(&done, "sweep 0.3");
    nothing_found_in_full(&done, "sweep 0.3");
    let near = |p: Point3| p.x > 2.0 && (0.0..3.0).contains(&p.y) && (-1.0..2.0).contains(&p.z);
    smooth_joins(&done, "sweep 0.3", &near);
}

/// Row `PF2527`: `PT67h` on a procedural `T`, every edge of the twisted-sweep L-step
/// rounded 1.0 or 1.5. scx refused at a rail (`RailOff`: the net's row, on `T` within 1e-13,
/// is parametrised up to 8.6e-6 apart from the traced rail; its pcurve is now fitted by
/// inversion), then at 1.5 at the corner (`SideLeavesTangentPlane`: the side on `T` crossed
/// three of the window image's knots and `compose` kept one cut, docs/12
/// `mx-compose-unsorted-cuts`). Both build solids with nothing in the `Full` check.
/// The volumes are the rolled ball's, from outside the kernel (row `PF7279`). The pin builds 880.391891145404 and 851.851713991602 (44
/// faces, valid; probe at ba1011fe0d), and its fill kinks against its neighbour by 4.4e-4 /
/// 2.7e-4 rad (docs/12 `concave-nxn-fitted-t-fill-seam`).
#[test]
fn pf2527_the_pt67h_fill_on_a_twisted_sweep_face_builds() {
    let blk = bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]);
    let side = twisted_wall(0.1);
    for (r, scx) in [(1.0, 880.472_933_195), (1.5, 851.851_669_073)] {
        let done =
            curved_side(&blk, &side, r, r).unwrap_or_else(|e| panic!("PT67h sweep {r}: {e}"));
        clean_solid_near(&done, &format!("PT67h sweep {r}"), scx, rolled_share());
        nothing_found_in_full(&done, &format!("PT67h sweep {r}"));
        let near =
            |p: Point3| p.x > 2.0 && (-1.0..3.5).contains(&p.y) && (-2.0..2.0).contains(&p.z);
        smooth_joins(&done, &format!("PT67h sweep {r}"), &near);
    }
}

/// The L-step `b` (`K` along `x` at `y = 1, z = 0`) with `K` rounded `k` and every other edge
/// `r` but its seams (an edge with both sides on one face), in one call.
fn step_rounded(b: &Brep, k: f64, r: f64) -> Result<Brep, String> {
    let kk = edge_at(b, [2.5, 1.0, 0.0]).ok().unwrap();
    let rest: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
            e.id() != kk && !(fs.len() == 2 && fs[0] == fs[1])
        })
        .map(|e| e.id())
        .collect();
    blend_body(
        b,
        &[round(&rest, r), round(&[kk], k)],
        &BlendOptions::default(),
    )
    .map_err(|e| format!("{:?}", e.map(|e| format!("{e:?}"))))
}

/// Row `PF2845`: concave N x N corners whose exact G1 fill has no solution take the pin's
/// fill. The L-step on the cubic wall (`curved_side`, bulge 0.4 and 0.6) with `K` 1.5, and on
/// the drafted spline wall at draft 0 (`step_by_drafted_spline`, bulge 2) with `K` 0.6 and 1.0,
/// every other edge 0.5: the pin builds all four valid (its probe at 22ba5d37ce). scx refused
/// them `TwistsIncompatible` (the twists at the corner disagree past `1e-8` of its size). The
/// corner is now the pin's own fill (`corner_blend_4` with WR-547, as past the corner): a
/// clean solid with no `Full` finding, tangent to its neighbours within WR-547's half degree,
/// its ribs Sampled (`Owed::MixedCorner`). scx's own volumes are asserted (under Prove; within
/// 1e-8 under Defer and Sample); each is within
/// 1.1e-5 of the pin's (the corner's interior is not unique, row `PF1716`).
#[test]
fn pf2845_concave_nxn_corners_with_no_exact_fill_take_the_pins_fill() {
    let blk = bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]);
    // (the case, the body, K, scx's volume, the pin's)
    let cases: [(&str, Brep, f64, f64, f64); 4] = [
        (
            "nurbs 0.4",
            op(&blk, &cubic_wall(0.4), BooleanOp::Intersect),
            1.5,
            914.143_269_813_2,
            914.133_304_581_9,
        ),
        (
            "nurbs 0.6",
            op(&blk, &cubic_wall(0.6), BooleanOp::Intersect),
            1.5,
            923.227_916_978_9,
            923.223_888_783_4,
        ),
        (
            "draft 0",
            step_by_drafted_spline(0.0, 2.0),
            0.6,
            1_004.987_552_094_1,
            1_004.990_824_743_8,
        ),
        (
            "draft 0",
            step_by_drafted_spline(0.0, 2.0),
            1.0,
            1_005.919_026_134_7,
            1_005.922_644_388_4,
        ),
    ];
    for (name, b, k, scx, pin) in cases {
        let at = format!("{name} K {k}");
        let b = if name.starts_with("nurbs") {
            minus(&b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]))
        } else {
            b
        };
        let done = step_rounded(&b, k, 0.5).unwrap_or_else(|e| panic!("{at}: {e}"));
        let v = scx_volume(&done).unwrap();
        // under Defer and Sample the net rounds beside the corner are their deferred fits: the
        // volume moves by up to 4e-9 (nurbs 0.4 K 1.5)
        let rel = if crate::proofs::proofs().defers() {
            1e-8
        } else {
            1e-9
        };
        clean_solid_near(&done, &at, scx, rel);
        assert!(
            (v - pin).abs() <= 1.1e-5 * pin,
            "{at}: {v} against the pin's {pin}"
        );
        let doc = Document::default();
        let f =
            scx_check::check(&done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(f.list.is_empty(), "{at}: {:?}", f.list);
        assert_eq!(sampled::owed(&done), Some(Owed::MixedCorner), "{at}");
        let near = |p: Point3| p.x > 2.0 && (0.0..3.0).contains(&p.y) && (-1.0..2.0).contains(&p.z);
        let worst =
            corner_seam_angle(&done, &near).expect("the corner face, its sides and normals");
        assert!(worst < 0.5_f64.to_radians(), "{at}: seam angle {worst:.3e}");
    }
}

/// Row `PF2845` under `Proofs::Sample` (SolidCraft's default): a net round's certificate is
/// deferred there, so the exact fill's field is not turned onto the side on `T` (row
/// `PF2843`'s cap needs it) and its first-order solve fails at the mate. Every concave N x N
/// corner on the cubic and drafted walls was refused `SideLeavesTangentPlane` under Sample
/// while Prove built it. It is now the pin's fill, as the pin builds it: the cubic wall's
/// bulge 0.8 with `K` 1.0 and the drafted wall's draft -0.05 with `K` 0.6 are clean solids
/// with no `Full` finding, their corners Sampled (`Owed::MixedCorner`), scx's own volumes
/// asserted, each within 3.1e-6 of the pin's (its probe at 22ba5d37ce).
#[test]
fn pf2845_under_sample_a_net_rounds_concave_nxn_corner_takes_the_pins_fill() {
    let blk = bx([-5.0, -5.0, -5.0], [20.0, 10.0, 10.0]);
    let step = |b: &Brep| minus(b, &bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]));
    // (the case, the body, K, scx's volume, the pin's)
    let cases: [(&str, Brep, f64, f64, f64); 2] = [
        (
            "nurbs 0.8",
            step(&op(&blk, &cubic_wall(0.8), BooleanOp::Intersect)),
            1.0,
            930.776_708_670_2,
            930.777_336_454_6,
        ),
        (
            "draft -0.05",
            step_by_drafted_spline(-0.05, 2.0),
            0.6,
            1_026.486_091_998_3,
            1_026.489_259_702_4,
        ),
    ];
    let settings = Settings::new()
        .with_budget(BUDGET)
        .with_proofs(scx_brep::op::Proofs::Sample);
    for (name, b, k, scx, pin) in cases {
        let at = format!("{name} K {k}");
        let kk = edge_at(&b, [2.5, 1.0, 0.0]).ok().unwrap();
        let rest: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let fs: Vec<_> = e.uses().map(|u| u.face().id()).collect();
                e.id() != kk && !(fs.len() == 2 && fs[0] == fs[1])
            })
            .map(|e| e.id())
            .collect();
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = scx_blend::blend_with(
            &b,
            &[round(&rest, 0.5), round(&[kk], k)],
            &BlendOptions::default(),
            &mut cx,
        )
        .unwrap_or_else(|e| panic!("{at}: {e:?}"))
        .done
        .body;
        let v = scx_volume(&done).unwrap();
        clean_solid_near(&done, &at, scx, 1e-9);
        assert!(
            (v - pin).abs() <= 3.1e-6 * pin,
            "{at}: {v} against the pin's {pin}"
        );
        let f =
            scx_check::check(&done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(f.list.is_empty(), "{at}: {:?}", f.list);
        assert_eq!(sampled::owed(&done), Some(Owed::MixedCorner), "{at}");
    }
}

/// Row `PF2845`: the drafted spline wall drafted in by 0.05 and 0.087 rad was refused
/// `TaperRefusal::Folds` before the blend ran (the cubic's offset passes its radius of
/// curvature at both its smooth joints). The pin trims the offsets where they cross and
/// builds the wall; scx now does too (scx-taper
/// `a_cubics_wall_folding_at_its_smooth_joints_is_cut_where_the_moved_curves_cross`), and
/// the step's concave N x N corner blends as on the other drafts: a clean solid with no
/// `Full` finding, scx's own volume asserted (Prove and Defer the exact corner fill, Sample
/// the pin's), within 1.7e-5 of the pin's (22ba5d37ce). The rest of the gap to the pin is
/// the fill-shape band of row `PF1716` (2.3e-5 at draft 0.02).
#[test]
fn pf2845_a_drafted_wall_folding_at_its_joints_builds_and_its_corner_blends() {
    // (draft, K, scx's volume under Prove and Defer, under Sample, the pin's)
    let cases = [
        (
            0.05,
            0.3,
            983.067_350_561_7,
            983.064_991_905_7,
            983.060_287_000_7,
        ),
        (
            0.087,
            0.6,
            967.341_963_352_4,
            967.338_261_872_4,
            967.326_470_485_1,
        ),
    ];
    for (draft, k, prove, sample, pin) in cases {
        let at = format!("draft {draft} K {k}");
        let b = step_by_drafted_spline(draft, 2.0);
        let done = step_rounded(&b, k, 0.5).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        let v = scx_volume(&done).unwrap();
        let scx = if matches!(crate::proofs::proofs(), scx_brep::op::Proofs::Sample) {
            sample
        } else {
            prove
        };
        clean_solid_near(&done, &at, scx, 1e-9);
        assert!(
            (v - pin).abs() <= 1.7e-5 * pin,
            "{at}: {v} against the pin's {pin}"
        );
        let doc = Document::default();
        let f =
            scx_check::check(&done, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(f.list.is_empty(), "{at}: {:?}", f.list);
    }
}
