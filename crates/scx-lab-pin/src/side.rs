// Written for solidcorex. Apache-2.0.
//! A case's recipe built on the pinned solidcore, through its application operations
//! (`solidcore-ops`, the entries SolidCraft calls), with every upstream fix on as SolidCraft's
//! backend runs them.
//!
//! The lab's host calls map one to one:
//!
//! | lab node | pin |
//! |---|---|
//! | `cylinder(frame, r, h)` | `make_cylinder([0; 3], r, h)` then `Body::transform` by the frame |
//! | `sphere(frame, r)` | `make_sphere([0; 3], r)` then the frame |
//! | `torus(frame, R, r)` | `make_torus([0; 3], R, r)` then the frame |
//! | `box(frame, size)` | `make_box([0; 3], size)` then the frame |
//! | `loft(frame_a, profile_a, frame_b, profile_b, #{ leave, strength })` | `crate::loft::make`: the sections matched by `sweep::match_loft_section_runs`, lofted by `sweep::loft_leaving` (or `sweep::loft` with both ends free), degree 1, capped |
//! | `union` / `subtract` / `intersect` | [`crate::booleans::boolean`]: `boolean::boolean` inside the application's wrapper (`session::settling_contacts_held`, `settling_latitudes`), because the bare call can give a body SolidCraft refuses or builds otherwise (an empty result is not made, `Empty`; a wrong one the wrapper refuses is `RefutedAtDip` or `UnionLostMaterial`) |
//! | `revolved(frame, profile)` | `crate::revolved::make`: `sweep::join_profile_arcs`, then `sweep::revolve` by a full turn |
//! | `extruded(frame, profile, height)` / `raised(shape, point, normal, height)` | `crate::extruded::make`: each spline's spans one curve by `sweep::join_profile_pieces`, `sweep::extrude`, capped |
//! | `chord_round` / `curvature_round` | `blend_ordered` with `Blend::Chord` / `Blend::Curvature` |
//! | `turned(shape, point, axis, deg)` | `Body::transform` of a copy by the turn, the matrix scx takes |
//! | `push(shape, face, d)` | `offset::transform_face`, a move of `d` along the face's normal, no turn (one face) |
//! | `offset_faces(shape, faces, d)` | `offset::offset_faces` |
//! | `sheet(frame, path, width)` | `crate::sheet::make`: `sweep::extrude` of the path's curve, no caps |
//! | `trim(sheet, tool, points)` | `trim::trim_sheet` |
//! | `split(body, tool, point)` | `crate::sheet::split`: `trim::split_sheet` for a sheet, `split::split_body_by_sheet` for a solid, the piece at the point |
//! | `round` / `chamfer` of `between(a, b)` or `in_plane(a, point, normal)` | one `blend_ordered` of every selection's edges, `Blend::Round` / `Blend::Chamfer`, one size, `Corners::Filled`, default options but `edge_overflow` |
//! | `loft_seams(a)` | the record edges from a corner of the loft's first profile to a point off its plane (the same rule as scx's) |
//! | options `#{ overflow: "keep_edges" / "roll_past" }` | `BlendOptions::edge_overflow`, `EdgeOverflow::KeepEdges` / `RollPast` (the default `KeepEdges`, as scx's) |
//! | option `#{ wall_foot: "stop" / "cut_under" }` | none: the pin's rounds stop at a wall's foot and its chamfers cut under, whatever is asked |
//! | option `#{ one_plane: true }` | none: the pin builds the ridge, whatever is asked |
//! | a chamfer's option `#{ size: "radius" }` | none (`lab_no_call_chamfer_by_radius`, PF11637) |
//! | option `#{ setback: d }` | a `SetBack` of `d` at every vertex three or more of the edges share |
//! | option `#{ corner: "setback" }` | a `SetBack` of 1.5 times the size (scx's default) at every vertex just two of them share |
//! | the NURBS switch (`nurbs` = `on`, PF5895) | `SmApiTurnToNurbs` (`solidcore::topology::api_files::turn_to_nurbs`) on each input of the final operation, just before it |
//!
//! The frame is scx's own ([`scx_lab::run::frame`]): the matrix's rows are its x, y and z axes and
//! its origin, so both kernels place a primitive alike, seam included (both put a cylinder's and
//! a sphere's seam on the frame's x axis).
//!
//! **Edges by origin**, as the lab picks them on scx: each primitive's faces carry its node
//! number through the pin's provenance hook ([`solidcore_ops::provenance`]: a split piece and a
//! merge or coincidence survivor keep every number they meet), and a blend takes the record
//! edges with a face descended from one side's primitives and another face from the other's. The
//! same refusals as on scx: overlapping sides (`lab_between_overlaps`) and no edge
//! (`lab_no_edges`).
//!
//! `in_plane` picks the record edges of the record's plane faces (`Plane`, `PlaneThrough`)
//! descended from its shape that lie in its plane ([`scx_lab::case::same_plane`], as on scx).
//!
//! **Every operand is read back** from the record of the body before (`as_read`), its origins
//! kept, as SolidCraft imports the input of each operation from its record. **A NURBS twin is
//! not on that route**: none of its bodies is read back, first operation to last. The import
//! takes a NURBS cylinder for a cylinder again, so a net read back is no net; and it gives a line
//! no ends, so what is built from a body read back gets nets kilometres long, trimmed to its edges.
//!
//! **The NURBS switch** converts with the pin's own `turn_to_nurbs`, which rewrites surfaces
//! and edge curves in place (face and edge numbers, and so the origins, kept). What it does to
//! each face is read from the record before and after ([`scx_lab::nurbs`]): a plane, cylinder,
//! cone, sphere or torus becomes its exact NURBS form; a ball patch, blend, sweep or placed
//! revolution takes the NURBS net the pin holds for it, which is its fitted approximation,
//! listed as inexact; a face still not NURBS after it is listed as left. A curve that is not a
//! line, circle, ellipse or B-spline before (an intersection curve, a polyline) is approximated
//! and counted in `curves_left`.
//!
//! The shown shape is then checked by the pin's own validity check (`Body::check`, every test),
//! measured (`Body::volume`), counted, its faces counted by surface kind (the record's), and its
//! record written as an `SCBREP05` file and read into scx ([`scx_import_sc::read`], then
//! [`scx_import_sc::open`] under [`Trust::Exact`](scx_import_sc::Trust::Exact)): the body the lab
//! compares with scx's.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Once;

use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_lab::case::{
    Bend, BlendKind, Case, Edges, FaceName, Node, Op, Origin, Overflow, Pick, Place, net_in_plane,
    same_plane,
};
use scx_lab::nurbs::{Conversion, Converted};
use scx_lab::push::{Pushed, Way};
use scx_lab::run::{NotMade, Outcome};
use solidcore_ops as ops;
use solidcore_ops::Order;
use solidcore_ops::blend::{Blend, BlendOptions, Corners, EdgeOverflow, SetBack};
use solidcore_ops::boolean::BooleanOp;
use solidcore_ops::check::CheckLevel;
use solidcore_ops::provenance::{CarriedBy, Carrier, FIRST_ID, Provenance};
use solidcore_ops::{Body, make_box, make_cylinder, make_sphere, make_torus};
use solidcore_record::brep::{Brep as Record, Curve, Loop, Surface};
use solidcore_record::native::{Runtime, Saved, encode};

use crate::booleans::Refusal;
use crate::view::{Asks, OpenedIds, PinFace, PinLine, PinMesh, pin_lines, pin_mesh};

/// The relative accuracy the pin's volume and area are integrated to (the lab's scx ones').
const VOLUME_ACCURACY: f64 = 1e-10;

/// The pin's validity check of a body: how many tests failed and which.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Validity {
    /// Failed tests; 0 when the pin finds the body valid.
    pub failures: usize,
    /// The failed tests' numbers (`SmBrep::Test #82` is 82), in the report's order.
    pub tests: Vec<u32>,
}

/// How the pin's body read into scx.
#[derive(Debug, Clone)]
pub enum Read {
    /// Read exactly as the pin wrote it.
    Opened(Brep),
    /// Not read: the step and the error's name.
    Refused(String),
}

/// The pin's result at a point.
#[derive(Debug, Clone)]
pub struct PinRun {
    /// 4 valid, 2 differs (valid, two shapes not standing as the script says), 1 invalid (the pin's check failed a test, or could not run), 0 not made.
    pub outcome: Outcome,
    /// The first shape not made, by the pin's error name.
    pub not_made: Option<NotMade>,
    /// The pin's check of the shown body.
    pub validity: Option<Validity>,
    /// The check's error name, where it did not run.
    pub check_error: Option<String>,
    /// How two shapes stand where that is not as the script says ([`scx_lab::apart`]): the only
    /// expectations asked of the pin.
    pub unmet: Vec<String>,
    /// The shown body's volume, or the pin's error name.
    pub volume: Option<Result<f64, String>>,
    /// The shown body's boundary area, or the pin's error name.
    pub area: Option<Result<f64, String>>,
    /// Faces, edges and vertices of the shown body.
    pub counts: Option<[usize; 3]>,
    /// The shown body's faces by surface kind (the record's, named as the lab names scx's).
    pub surfaces: BTreeMap<String, usize>,
    /// The shown body's tolerance, the pin's.
    pub tolerance: Option<f64>,
    /// The shown body read into scx.
    pub read: Option<Read>,
    /// The scx id each record entity was opened as, where the body read into scx.
    pub opened_ids: Option<OpenedIds>,
    /// The pin's check report, line by line, each edge it names at its record position.
    pub lines: Vec<PinLine>,
    /// The shown body's faces by record position, kind and area (asked: [`Asks::pin_mesh`]).
    pub faces: Vec<PinFace>,
    /// The pin's own display mesh of the shown body (asked: [`Asks::pin_mesh`]), or why
    /// there is none.
    pub mesh: Option<Result<PinMesh, String>>,
    /// How long each part of the pin's run took.
    pub timing: PinTiming,
    /// What the NURBS switch converted before the final operation (`None` with it off).
    pub nurbs: Option<Conversion>,
    /// Whether the pin ran with "Certify geometry" on (PF5984): every proof, as Prove runs scx.
    /// Off, blends, corner patches and offset sheets refine by sampling and are marked
    /// unproved, as SolidCraft's fast mode runs them.
    pub certified: bool,
    /// The shown body's faces (record positions) built uncertified and not proved: blends and
    /// offset sheets of a run with "Certify geometry" off (`Body::unchecked_faces`).
    pub unchecked: Vec<usize>,
}

/// How long each part of the pin's run took, in the seconds of [`run`]'s clock (`--timing`,
/// row PF5877): building the case's nodes, checking the shown body, measuring it (volume, area, counts, tolerance) and taking
/// its record and reading that into scx.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PinTiming {
    /// The case's nodes built on the pin.
    pub build: f64,
    /// The pin's check of the shown body (`CheckLevel::All`).
    pub check: f64,
    /// Volume, area, counts and tolerance.
    pub measure: f64,
    /// The body's record taken and read into scx.
    pub record: f64,
    /// The pin's display mesh and face areas (asked: [`Asks::pin_mesh`]).
    pub mesh: f64,
}

/// Which primitives' faces (node numbers, with the face's name where the primitive names
/// it) a face descends from: the provenance the pin carries.
#[derive(Clone, Debug, PartialEq)]
struct Origins(BTreeSet<Origin>);

/// What a side of a selection picks ([`Case::picked`]).
type Picked = BTreeSet<(usize, Option<FaceName>)>;

/// Whether the record face `f` descends from a face `set` picks.
fn picked_face(carried: &CarriedBy<Origins>, f: usize, set: &Picked) -> bool {
    carried
        .faces
        .get(f)
        .and_then(Option::as_ref)
        .is_some_and(|o| o.0.iter().any(|&x| Case::picks(set, x)))
}

impl Origins {
    fn joined(&self, other: Option<&Self>) -> Self {
        Self(
            self.0
                .iter()
                .chain(other.into_iter().flat_map(|o| o.0.iter()))
                .copied()
                .collect(),
        )
    }
}

impl Provenance for Origins {
    const ID: u64 = FIRST_ID;
    fn split(&self, child: Option<&Self>) -> Option<Self> {
        Some(self.joined(child))
    }
    fn merge(&self, result: Option<&Self>) -> Option<Self> {
        Some(self.joined(result))
    }
    fn coincident(&self, onto: Option<&Self>) -> Option<Self> {
        Some(self.joined(onto))
    }
}

/// An error's name: its variant's, from its debug text.
pub(crate) fn variant_name(debug: &str) -> String {
    debug
        .split(|c: char| !c.is_alphanumeric() && c != '_')
        .next()
        .unwrap_or("")
        .to_string()
}

fn pin_error(node: usize, e: &ops::Error) -> NotMade {
    NotMade {
        node,
        kind: "pin".to_string(),
        name: variant_name(&format!("{e:?}")),
        // the pin's error names no scx entity
        entities: Vec::new(),
    }
}

/// The application's refusal of a boolean, the pin's own error where it has one.
fn boolean_refusal(node: usize, e: &Refusal) -> NotMade {
    let name = match e {
        Refusal::Pin(e) => return pin_error(node, e),
        Refusal::Refuted => "RefutedAtDip",
        Refusal::LostMaterial => "UnionLostMaterial",
    };
    NotMade {
        node,
        kind: "pin".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

fn lab_refusal(node: usize, name: &str) -> NotMade {
    NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

/// Every upstream fix on, once per process, as SolidCraft's backend names them.
fn fixes() {
    static ONCE: Once = Once::new();
    ONCE.call_once(|| {
        // An unknown name cannot happen (the names are the kernel's own list); a refusal leaves
        // the fixes as they were, which the report cannot see, so it is not hidden: the build
        // would fail every case alike.
        let _ = ops::session::set_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied());
    });
}

/// The pin's matrix for a placement: rows x, y, z, then the origin (`p' = p·A + t`).
fn matrix(at: &Place) -> Option<[[f64; 4]; 4]> {
    let f = scx_lab::run::frame(at)?;
    let row = |v: [f64; 3], w: f64| [v[0], v[1], v[2], w];
    Some([
        row(f.x().as_vec().to_array(), 0.0),
        row(f.y().as_vec().to_array(), 0.0),
        row(f.z().as_vec().to_array(), 0.0),
        row(f.origin().to_array(), 1.0),
    ])
}

/// How a primitive names its faces, read from its record in its own frame.
#[derive(Clone, Copy)]
enum Names {
    /// None: a sphere's or a torus's.
    None,
    /// A box of these sizes: a face on `x = 0` is `-x`, on `x = size x` `+x`, and so on.
    Block([f64; 3]),
    /// A cylinder of this height: its caps `-z` and `+z`, every other face `side`.
    Cylinder(f64),
}

/// The name of a face of a primitive whose vertices, in the primitive's frame, are `pts`.
fn face_name(names: Names, pts: &[[f64; 3]]) -> Option<FaceName> {
    const TOL: f64 = 1e-9;
    let all_at = |axis: usize, at: f64| {
        !pts.is_empty()
            && pts.iter().all(|p| {
                p.get(axis)
                    .is_some_and(|c| (c - at).abs() <= TOL * (1.0 + at.abs()))
            })
    };
    match names {
        Names::None => None,
        Names::Block(size) => {
            let minus = [FaceName::MinusX, FaceName::MinusY, FaceName::MinusZ];
            let plus = [FaceName::PlusX, FaceName::PlusY, FaceName::PlusZ];
            (0..3).find_map(|a| {
                if all_at(a, 0.0) {
                    minus.get(a).copied()
                } else if all_at(a, size.get(a).copied().unwrap_or(f64::NAN)) {
                    plus.get(a).copied()
                } else {
                    None
                }
            })
        }
        Names::Cylinder(h) => Some(if all_at(2, 0.0) {
            FaceName::MinusZ
        } else if all_at(2, h) {
            FaceName::PlusZ
        } else {
            FaceName::Side
        }),
    }
}

/// A primitive placed and its faces tagged with its node and, where it names them, their
/// names ([`face_name`], from the record's vertices taken back into the primitive's frame).
fn primitive(
    i: usize,
    at: &Place,
    names: Names,
    make: impl FnOnce() -> ops::Result<Body>,
) -> Result<Body, NotMade> {
    let m = matrix(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
    let f = scx_lab::run::frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
    let body = make().map_err(|e| pin_error(i, &e))?;
    body.transform(&m).map_err(|e| pin_error(i, &e))?;
    let (record, order) = body.to_record().map_err(|e| pin_error(i, &e))?;
    let (o, x, y, z) = (
        f.origin().to_array(),
        f.x().as_vec().to_array(),
        f.y().as_vec().to_array(),
        f.z().as_vec().to_array(),
    );
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let local = |p: [f64; 3]| {
        let d = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
        [dot(d, x), dot(d, y), dot(d, z)]
    };
    let tags = record
        .faces
        .iter()
        .enumerate()
        .map(|(fi, face)| {
            let mut pts = Vec::new();
            for l in &face.loops {
                if let Loop::Edges { edges } = l {
                    for e in edges {
                        let Some(edge) = record.edges.get(e.edge as usize) else {
                            continue;
                        };
                        for v in edge.vertices {
                            if let Some(v) = record.vertices.get(v as usize) {
                                pts.push(local(v.point));
                            }
                        }
                    }
                }
            }
            let origin = Origin {
                node: i,
                face: face_name(names, &pts),
                joined: false,
            };
            (Carrier::Face(fi), Origins(BTreeSet::from([origin])))
        })
        .collect();
    body.attach(&order, tags).map_err(|e| pin_error(i, &e))?;
    Ok(body)
}

/// The record edges of `body` between a face `a` picks and another face `b` picks.
fn joint(
    body: &Body,
    record: &Record,
    order: &Order,
    a: &Picked,
    b: &Picked,
) -> ops::Result<Vec<usize>> {
    let carried = body.carried::<Origins>(order)?;
    let from = |f: usize, set: &Picked| picked_face(&carried, f, set);
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    Ok(faces_of
        .iter()
        .enumerate()
        .filter(|(_, faces)| {
            faces
                .iter()
                .any(|&fa| from(fa, a) && faces.iter().any(|&fb| fb != fa && from(fb, b)))
        })
        .map(|(e, _)| e)
        .collect())
}

/// The record edges of `m` one selection `sel` of the blend node `i` picks, in record order (as
/// on scx: `scx_lab::run`'s selection, the pin's body read by the same rules).
fn selected(
    case: &Case,
    i: usize,
    m: &Body,
    record: &Record,
    order: &Order,
    sel: &Edges,
) -> Result<Vec<usize>, NotMade> {
    match *sel {
        Edges::Between(a, b) => joint(m, record, order, &case.picked(a), &case.picked(b)),
        Edges::InPlane { of, point, normal } => in_plane(
            m,
            record,
            order,
            &case.picked(Pick::Shape(of)),
            point,
            normal,
        ),
        Edges::Meeting {
            of,
            planes: [(pa, na), (pb, nb)],
        } => {
            let of = case.picked(Pick::Shape(of));
            in_plane(m, record, order, &of, pb, nb).and_then(|b| {
                in_plane(m, record, order, &of, pa, na)
                    .map(|a| a.into_iter().filter(|e| b.contains(e)).collect())
            })
        }
        Edges::Bent { of, bend } => {
            return bent(m, record, order, &case.picked(Pick::Shape(of)), bend)
                .map_err(|e| pin_error(i, &e))?
                .map_err(|name| lab_refusal(i, name));
        }
        Edges::At { ref points } | Edges::Outline { ref points } => {
            let opened = open(record.clone()).map_err(|_| lab_refusal(i, "lab_pick_unread"))?;
            let picked = match sel {
                Edges::Outline { .. } => scx_lab::hollow::outline_at(&opened.body, points),
                _ => scx_lab::hollow::edges_at(&opened.body, points),
            }
            .map_err(|name| lab_refusal(i, name))?;
            // the record's edges by the ids they opened as
            return Ok((0..record.edges.len())
                .filter(|&e| {
                    opened
                        .index
                        .edges
                        .get(e)
                        .is_some_and(|x| picked.contains(x))
                })
                .collect());
        }
        Edges::LoftSeams { of } => loft_seams(case, m, record, order, of),
        Edges::Swept { of, part, at } => {
            return swept_edges(case, m, record, order, of, (part, at))
                .map_err(|e| pin_error(i, &e))?
                .map_err(|name| lab_refusal(i, name));
        }
        Edges::Side {
            ref of,
            point,
            normal,
        } => {
            let picked = selected(case, i, m, record, order, of)?;
            // read on the pin's body opened into scx, by the one rule both sides share
            let Ok(opened) = open(record.clone()) else {
                return Err(lab_refusal(i, "lab_side_unread"));
            };
            let mut out = Vec::new();
            for e in picked {
                let Some(&id) = opened.index.edges.get(e) else {
                    return Err(lab_refusal(i, "lab_side_unread"));
                };
                if scx_lab::case::on_side(&opened.body, id, point, normal) == Some(true) {
                    out.push(e);
                }
            }
            return Ok(out);
        }
    }
    .map_err(|e| pin_error(i, &e))
}

/// The record edges of `body` bounding a face descended from `of` whose bend is `bend`, read by
/// the lab's one reading ([`scx_lab::case::bend_of`]) on the record opened into scx ([`open`]),
/// so the pin's body picks as scx's does. `Ok(Err(name))` names the lab refusal: the record
/// not opened (`lab_bend_unread`) or an edge's side not proved (`lab_bend_undecided`).
fn bent(
    body: &Body,
    record: &Record,
    order: &Order,
    of: &Picked,
    bend: Bend,
) -> ops::Result<Result<Vec<usize>, &'static str>> {
    let carried = body.carried::<Origins>(order)?;
    let mut candidates = BTreeSet::new();
    for (f, face) in record.faces.iter().enumerate() {
        if !picked_face(&carried, f, of) {
            continue;
        }
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                candidates.extend(edges.iter().map(|e| e.edge as usize));
            }
        }
    }
    let Ok(opened) = open(record.clone()) else {
        return Ok(Err("lab_bend_unread"));
    };
    let mut out = Vec::new();
    for e in candidates {
        let Some(&id) = opened.index.edges.get(e) else {
            return Ok(Err("lab_bend_unread"));
        };
        match scx_lab::case::bend_of(&opened.body, id) {
            Ok(b) if b == Some(bend) => out.push(e),
            Ok(_) => {}
            Err(_) => return Ok(Err("lab_bend_undecided")),
        }
    }
    Ok(Ok(out))
}

/// The record edges of `body` bounding only faces descended from one sweep of `of`'s
/// primitives that the [`Edges::Swept`] selection `(part, at)` takes, read on the
/// body opened in scx ([`scx_lab::swept::pick`], as on scx); `Err` (the lab's refusal) where
/// the body does not open or an edge is not read.
fn swept_edges(
    case: &Case,
    body: &Body,
    record: &Record,
    order: &Order,
    of: usize,
    (part, at): (scx_lab::swept::Part, scx_lab::swept::Where),
) -> ops::Result<Result<Vec<usize>, &'static str>> {
    let carried = body.carried::<Origins>(order)?;
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    let Ok(opened) = open(record.clone()) else {
        return Ok(Err("lab_swept_unread"));
    };
    let mut out = BTreeSet::new();
    for n in case.primitives(of) {
        let Some(Node::Swept(s)) = case.nodes.get(n) else {
            continue;
        };
        let set = case.picked(Pick::Shape(n));
        let picked = match scx_lab::swept::pick(s, &opened.body, part, at) {
            Ok(p) => p,
            Err(name) => return Ok(Err(name)),
        };
        for id in picked {
            let Some(e) = opened.index.edges.iter().position(|&i| i == id) else {
                return Ok(Err("lab_swept_unread"));
            };
            if faces_of.get(e).is_some_and(|fs| {
                !fs.is_empty() && fs.iter().all(|&f| picked_face(&carried, f, &set))
            }) {
                out.insert(e);
            }
        }
    }
    Ok(Ok(out.into_iter().collect()))
}

/// The identity placement: a primitive built in world coordinates.
const IDENTITY: Place = Place {
    origin: [0.0; 3],
    z: [0.0, 0.0, 1.0],
    x: [1.0, 0.0, 0.0],
};

/// The record edges of `body` between two faces descended from one loft of `of`'s primitives,
/// at a corner of its first section ([`scx_lab::loft::Loft::is_seam`], as on scx).
fn loft_seams(
    case: &Case,
    body: &Body,
    record: &Record,
    order: &Order,
    of: usize,
) -> ops::Result<Vec<usize>> {
    let carried = body.carried::<Origins>(order)?;
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    let point = |v: u32| record.vertices.get(v as usize).map(|v| v.point);
    let mut out = BTreeSet::new();
    for n in case.primitives(of) {
        let Some(Node::Loft(l)) = case.nodes.get(n) else {
            continue;
        };
        let set = case.picked(Pick::Shape(n));
        let corners = l.corners();
        for (e, faces) in faces_of.iter().enumerate() {
            let Some(edge) = record.edges.get(e) else {
                continue;
            };
            let [a, b] = edge.vertices;
            let (Some(a), Some(b)) = (point(a), point(b)) else {
                continue;
            };
            if !faces.is_empty()
                && faces.iter().all(|&f| picked_face(&carried, f, &set))
                && l.is_seam(&corners, [a, b])
            {
                out.insert(e);
            }
        }
    }
    Ok(out.into_iter().collect())
}

/// The record edges of `body` bounding a plane face descended from `of` that lies in the plane
/// through `point` square to `normal` ([`same_plane`]), or a NURBS face whose net lies in it
/// ([`net_in_plane`]).
fn in_plane(
    body: &Body,
    record: &Record,
    order: &Order,
    of: &Picked,
    point: [f64; 3],
    normal: [f64; 3],
) -> ops::Result<Vec<usize>> {
    let carried = body.carried::<Origins>(order)?;
    let mut out = BTreeSet::new();
    for (f, face) in record.faces.iter().enumerate() {
        let from = picked_face(&carried, f, of);
        let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let plane = match &face.surface {
            Surface::Plane {
                origin,
                u_axis,
                v_axis,
            } => Some((*origin, cross(*u_axis, *v_axis))),
            Surface::PlaneThrough {
                origin,
                u_point,
                v_point,
            } => Some((
                *origin,
                cross(sub(*u_point, *origin), sub(*v_point, *origin)),
            )),
            _ => None,
        };
        // the NURBS switch's image of a plane face: its net in the plane
        let net = match &face.surface {
            Surface::Spline { points, .. } => Some(points.iter().flatten().copied().collect()),
            Surface::RationalSpline { homogeneous, .. } => homogeneous
                .iter()
                .flatten()
                .map(|h| (h[3] != 0.0).then(|| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]))
                .collect::<Option<Vec<[f64; 3]>>>(),
            _ => None,
        };
        let flat = net.is_some_and(|n: Vec<[f64; 3]>| net_in_plane(&n, point, normal));
        if !from || !(flat || plane.is_some_and(|(o, n)| same_plane(o, n, point, normal))) {
            continue;
        }
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                out.extend(edges.iter().map(|e| e.edge as usize));
            }
        }
    }
    Ok(out.into_iter().collect())
}

/// What the pin's conversion does to a record face of this surface (module docs): `None` for
/// an exact form, else why not.
fn face_form(s: &Surface) -> Option<&'static str> {
    match s {
        Surface::Plane { .. }
        | Surface::PlaneThrough { .. }
        | Surface::Cylinder { .. }
        | Surface::Cone { .. }
        | Surface::Sphere { .. }
        | Surface::Torus { .. }
        | Surface::Spline { .. }
        | Surface::RationalSpline { .. } => None,
        Surface::BallPatch { .. } => Some("approximated: the ball patch's NURBS net"),
        Surface::Blend { .. } => Some("approximated: the blend's fitted NURBS net"),
        Surface::Sweep { .. } => Some("approximated: the sweep's fitted NURBS net"),
        Surface::PlacedRevolution { .. } => Some("approximated: the revolution's NURBS net"),
    }
}

/// Whether the pin's conversion gives this curve its exact NURBS form.
const fn curve_exact(c: &Curve) -> bool {
    matches!(
        c,
        Curve::Line { .. }
            | Curve::Circle { .. }
            | Curve::Ellipse { .. }
            | Curve::Spline { .. }
            | Curve::RationalSpline { .. }
    )
}

/// `body` converted in place by the pin's `turn_to_nurbs` and what it did ([`Converted`]),
/// from its record before and after.
fn to_nurbs(body: &Body, node: usize) -> Result<Converted, String> {
    let name = |e: &ops::Error| variant_name(&format!("{e:?}"));
    let (before, _) = body.to_record().map_err(|e| name(&e))?;
    ops::session::with_body("SmApiTurnToNurbs", body, |k, b| {
        solidcore::topology::api_files::turn_to_nurbs(k, Some(b))
    })
    .map_err(|e| name(&e))?;
    let (after, _) = body.to_record().map_err(|e| name(&e))?;
    let mut c = Converted {
        node,
        faces: after.faces.len(),
        edges: after.edges.len(),
        ..Converted::default()
    };
    for (f, face) in after.faces.iter().enumerate() {
        let was = before.faces.get(f).map(|b| &b.surface);
        if surface_kind(&face.surface) != "nurbs" {
            c.inexact
                .push((f.to_string(), "left in its own form".to_string()));
        } else if let Some(why) = was.and_then(face_form) {
            c.inexact.push((f.to_string(), why.to_string()));
        } else if was.is_some_and(|s| surface_kind(s) == "nurbs") {
            c.already += 1;
        } else {
            c.exact += 1;
        }
    }
    c.curves_left = before
        .edges
        .iter()
        .filter(|e| !curve_exact(&e.curve))
        .count();
    Ok(c)
}

type Built = Vec<Option<Result<Body, NotMade>>>;

/// Node `i` built; with the NURBS switch on and `i` the final operation, its inputs (copies)
/// converted first and the conversion written to `conversion` (a failed one: the node is not
/// made, `lab_nurbs_unconverted`). `handed` sees each converted input as the operation gets it.
fn build(
    case: &Case,
    i: usize,
    built: &Built,
    conversion: &mut Option<Conversion>,
    handed: &mut dyn FnMut(&Body),
) -> Result<Body, NotMade> {
    let convert = case.nurbs() && case.final_operation().is_some_and(|(n, _)| n == i);
    if convert {
        *conversion = Some(Conversion {
            node: i,
            // the pin has no switch: its operations recognise NURBS geometry as they always do
            promotion: true,
            ..Conversion::default()
        });
    }
    // each use reads its own body back, so a shape used twice is the same shape both times
    let mut get = |j: usize| -> Result<Body, NotMade> {
        let b = match built.get(j) {
            Some(Some(Ok(b))) => b,
            Some(Some(Err(e))) => return Err(e.clone()),
            _ => return Err(lab_refusal(i, "lab_operand_unbuilt")),
        };
        if !case.nurbs() {
            return as_read(b).map_err(|e| pin_error(i, &e));
        }
        let b = b.copy().map_err(|e| pin_error(i, &e))?;
        if !convert {
            return Ok(b);
        }
        let Some(c) = conversion.as_mut() else {
            return Err(lab_refusal(i, "lab_nurbs_unconverted"));
        };
        match to_nurbs(&b, j) {
            // one report per input, however many times it is used
            Ok(r) if !c.inputs.iter().any(|x| x.node == j) => c.inputs.push(r),
            Ok(_) => {}
            Err(e) => {
                c.error = Some(format!("node {j}: {e}"));
                return Err(lab_refusal(i, "lab_nurbs_unconverted"));
            }
        }
        handed(&b);
        Ok(b)
    };
    match case.nodes.get(i) {
        Some(Node::Cylinder { at, radius, height }) => {
            primitive(i, at, Names::Cylinder(*height), || {
                make_cylinder([0.0; 3], *radius, *height)
            })
        }
        Some(Node::Sphere { at, radius }) => {
            primitive(i, at, Names::None, || make_sphere([0.0; 3], *radius))
        }
        Some(Node::Torus { at, major, minor }) => {
            primitive(i, at, Names::None, || make_torus([0.0; 3], *major, *minor))
        }
        Some(Node::Block { at, size }) => {
            primitive(i, at, Names::Block(*size), || make_box([0.0; 3], *size))
        }
        Some(Node::Tapered(t)) => primitive(i, &t.at, Names::None, || crate::taper::make(t)),
        // built in world coordinates: placed by the identity
        Some(Node::Loft(l)) => primitive(i, &IDENTITY, Names::None, || crate::loft::make(l)),
        Some(Node::Railed(l)) => primitive(i, &IDENTITY, Names::None, || crate::railed::make(l)),
        Some(Node::Swept(s)) => primitive(i, &IDENTITY, Names::None, || crate::swept::make(s)),
        Some(Node::Revolved(r)) => {
            primitive(i, &IDENTITY, Names::None, || crate::revolved::make(r))
        }
        Some(Node::Extruded(x)) => {
            let o = x
                .outline()
                .ok_or_else(|| lab_refusal(i, "lab_profile_degenerate"))?;
            primitive(i, &IDENTITY, Names::None, || {
                crate::extruded::make(&o, x.height)
            })
        }
        Some(Node::Raised(r)) => {
            // the pin's body opened into scx, so both kernels read an outline by one code
            let m = get(r.body)?;
            let (record, _) = m.to_record().map_err(|e| pin_error(i, &e))?;
            let opened = open(record).map_err(|_| lab_refusal(i, "lab_side_unread"))?;
            let doc = scx_brep::Document::default();
            let mut plain = PlainCx::new();
            let o = scx_lab::extruded::outline(&opened.body, r, &mut plain.cx(&doc))
                .map_err(|name| lab_refusal(i, name))?;
            primitive(i, &IDENTITY, Names::None, || {
                crate::extruded::make(&o, r.height)
            })
        }
        Some(Node::Turned(t)) => {
            let body = get(t.body)?;
            let m =
                crate::revolved::matrix(t).ok_or_else(|| lab_refusal(i, "lab_turn_degenerate"))?;
            body.transform(&m).map_err(|e| pin_error(i, &e))?;
            Ok(body)
        }
        Some(Node::Moved(m)) => {
            let body = get(m.body)?;
            let m = crate::moved::matrix(m).ok_or_else(|| lab_refusal(i, "lab_move_degenerate"))?;
            body.transform(&m).map_err(|e| pin_error(i, &e))?;
            Ok(body)
        }
        Some(Node::Threaded(t)) => primitive(i, &IDENTITY, Names::None, || crate::moved::screw(t)),
        Some(Node::Bodies(all)) => {
            let parts = all.iter().map(|&j| get(j)).collect::<Result<Vec<_>, _>>()?;
            crate::moved::bodies(&parts).map_err(|e| pin_error(i, &e))
        }
        Some(Node::Pushed(p)) => {
            let m = get(p.body)?;
            pushed(case, i, p, &m)?;
            Ok(m)
        }
        Some(Node::Sheet(s)) => primitive(i, &IDENTITY, Names::None, || crate::sheet::make(s)),
        Some(Node::Stitched(all)) => {
            let parts = all.iter().map(|&j| get(j)).collect::<Result<Vec<_>, _>>()?;
            crate::sheet::stitched(&parts).map_err(|e| pin_error(i, &e))
        }
        Some(Node::Thickened(t)) => {
            let m = get(t.body)?;
            crate::sheet::thickened(t, &m).map_err(|e| pin_error(i, &e))?;
            Ok(m)
        }
        Some(Node::Trim { body, tool, keep }) => {
            let (a, b) = (get(*body)?, get(*tool)?);
            ops::trim::trim_sheet(&a, &b, keep).map_err(|e| pin_error(i, &e))
        }
        Some(Node::Split { body, tool, at }) => {
            let (a, b) = (get(*body)?, get(*tool)?);
            crate::sheet::split(&a, &b, *at)
                .map_err(|e| pin_error(i, &e))?
                .ok_or_else(|| lab_refusal(i, "lab_piece_undecided"))
        }
        Some(Node::Boolean {
            op: Op::Imprint,
            a,
            b,
        }) => {
            let (a, b) = (get(*a)?, get(*b)?);
            ops::boolean::imprint(a, b)
                .map(|(body, _)| body)
                .map_err(|e| pin_error(i, &e))
        }
        Some(Node::Boolean { op, a, b }) => {
            let (a, b) = (get(*a)?, get(*b)?);
            let op = match op {
                Op::Union => BooleanOp::Union,
                Op::Subtract => BooleanOp::Subtract,
                Op::Intersect | Op::Imprint => BooleanOp::Intersect,
            };
            crate::booleans::boolean(&a, &b, op)
                .map_err(|e| boolean_refusal(i, &e))?
                .ok_or_else(|| pin_error(i, &ops::Error::Empty))
        }
        Some(Node::Blend {
            body,
            from,
            kind,
            size,
            sizes,
            overflow,
            // scx's choice alone: the pin's rounds stop at a wall's foot, its chamfers cut under
            wall_foot: _,
            // the pin has one law: the face carried on
            extension: _,
            one_plane: _,
            law,
            setback,
            turns_set_back,
        }) => {
            if from
                .iter()
                .any(|e| matches!(*e.base(), Edges::Between(a, b) if case.overlaps(a, b)))
            {
                return Err(lab_refusal(i, "lab_between_overlaps"));
            }
            let m = get(*body)?;
            let (record, order) = m.to_record().map_err(|e| pin_error(i, &e))?;
            // every selection's edges, in record order, once each; a selection with none refused
            // with its size: the first's to pick it
            let mut all = BTreeMap::new();
            for (k, sel) in from.iter().enumerate() {
                let edges = selected(case, i, &m, &record, &order, sel)?;
                if edges.is_empty() {
                    return Err(lab_refusal(i, "lab_no_edges"));
                }
                let own = *sizes.get(k).unwrap_or(size);
                for e in edges {
                    all.entry(e).or_insert(own);
                }
            }
            let (edges, mut each): (Vec<usize>, Vec<f64>) = all.into_iter().unzip();
            if sizes.is_empty() {
                // one size for all, as the pin is asked it
                each.truncate(1);
            }
            let kind = match kind {
                BlendKind::Round => Blend::Round,
                BlendKind::Chamfer => Blend::Chamfer,
                // the pin has no such call
                BlendKind::ChamferByRadius => {
                    return Err(lab_refusal(i, "lab_no_call_chamfer_by_radius"));
                }
                BlendKind::Chord => Blend::Chord,
                BlendKind::Curvature => Blend::Curvature,
            };
            let pairs = blended_pairs(&m, &record, &order, &edges).map_err(|e| pin_error(i, &e))?;
            if let Some(law) = law {
                // SolidCraft's variable fillet on the pin (PF6354): one edge from its end
                // nearest the start, or one law along a tangent chain from its end nearest it.
                // The pin has no call for one law round sharp corners (`along`): its chain call
                // is asked, and answers for itself.
                let law = if law.each {
                    one_chain_law(case, i, &m, &record, &order, from, &edges, law)?
                } else {
                    law
                };
                let s = law.spline();
                match edges.as_slice() {
                    [e] => ops::fillet_variable_ordered(
                        &m, &order, *e, law.start, s.degree, &s.knots, &s.radii,
                    ),
                    _ => native_edges(&m, &order, &edges).and_then(|native| {
                        ops::fillet_variable_chain_from(
                            &m, &native, law.start, s.degree, &s.knots, &s.radii,
                        )
                    }),
                }
                .map_err(|e| pin_error(i, &e))?;
                joined_origins(&m, &pairs).map_err(|e| pin_error(i, &e))?;
                return Ok(m);
            }
            ops::blend_ordered(
                &m,
                &order,
                kind,
                &edges,
                &each,
                &{
                    let mut backs =
                        setback.map_or_else(Vec::new, |d| set_back(&record, &edges, d, |n| n >= 3));
                    if *turns_set_back {
                        // scx's default setback, 1.5 times the radius
                        backs.extend(set_back(&record, &edges, 1.5 * size, |n| n == 2));
                    }
                    backs
                },
                Corners::Filled,
                BlendOptions {
                    edge_overflow: match overflow {
                        None => EdgeOverflow::default(),
                        Some(Overflow::KeepEdges) => EdgeOverflow::KeepEdges,
                        Some(Overflow::RollPast) => EdgeOverflow::RollPast,
                    },
                    ..BlendOptions::default()
                },
            )
            .map_err(|e| pin_error(i, &e))?;
            joined_origins(&m, &pairs).map_err(|e| pin_error(i, &e))?;
            Ok(m)
        }
        Some(Node::Shell(s)) => {
            let m = get(s.body)?;
            let (order, open) = faces_at(&m, i, &s.open)?;
            // the wall inward: the pin's negative thickness, as scx's
            ops::offset::shell(&m, &order, &open, -s.wall).map_err(|e| pin_error(i, &e))?;
            Ok(m)
        }
        Some(Node::Draft(d)) => {
            let m = get(d.body)?;
            let f =
                scx_lab::run::frame(&d.at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            let (order, faces) = faces_at(&m, i, &d.faces)?;
            let up = f.z().as_vec().to_array();
            let angle = d.angle.to_radians();
            ops::offset::draft(&m, &order, &faces, d.at.origin, up, up, angle)
                .map_err(|e| pin_error(i, &e))?;
            Ok(m)
        }
        None => Err(lab_refusal(i, "lab_no_node")),
    }
}

/// The record order of `body` and its faces at `points`, by the lab's one rule
/// ([`scx_lab::hollow::faces_at`]) on the record opened into scx; none for no points.
fn faces_at(body: &Body, i: usize, points: &[[f64; 3]]) -> Result<(Order, Vec<usize>), NotMade> {
    let (record, order) = body.to_record().map_err(|e| pin_error(i, &e))?;
    if points.is_empty() {
        return Ok((order, Vec::new()));
    }
    let count = record.faces.len();
    let opened = open(record).map_err(|_| lab_refusal(i, "lab_pick_unread"))?;
    let picked =
        scx_lab::hollow::faces_at(&opened.body, points).map_err(|name| lab_refusal(i, name))?;
    let faces = (0..count)
        .filter(|&f| {
            opened
                .index
                .faces
                .get(f)
                .is_some_and(|x| picked.contains(x))
        })
        .collect();
    Ok((order, faces))
}

/// Every corner of `record` where a number of `edges` that `takes` says meet, set `d` back.
fn set_back(
    record: &Record,
    edges: &[usize],
    d: f64,
    takes: impl Fn(usize) -> bool,
) -> Vec<SetBack> {
    let mut met: BTreeMap<usize, usize> = BTreeMap::new();
    for e in edges.iter().filter_map(|&e| record.edges.get(e)) {
        for v in BTreeSet::from(e.vertices.map(|v| v as usize)) {
            *met.entry(v).or_default() += 1;
        }
    }
    met.into_iter()
        .filter(|&(_, n)| takes(n))
        .map(|(vertex, _)| SetBack {
            vertex,
            distance: d,
        })
        .collect()
}

/// The law of a round whose tangent chains each take one ([`scx_lab::law::Law::each`]), where
/// its `edges` are one chain: the pin's calls take one law and one start, for one edge or one
/// chain. Several chains it is not asked for (`lab_no_call_law_on_each_chain`, PF8126): no call
/// of the application operations takes a law for each, and the chain call would run one law on
/// through them, another round. That is the lab's refusal and says nothing of what the pin's
/// kernel would build. The chains and their laws are those of scx's side
/// ([`scx_lab::run::law_chains`]), read on the record opened into scx.
#[allow(clippy::too_many_arguments)]
fn one_chain_law<'a>(
    case: &Case,
    i: usize,
    m: &Body,
    record: &Record,
    order: &Order,
    from: &[Edges],
    edges: &[usize],
    law: &'a scx_lab::law::Law,
) -> Result<&'a scx_lab::law::Law, NotMade> {
    let unread = || lab_refusal(i, "lab_chain_unread");
    let opened = open(record.clone()).map_err(|_| unread())?;
    let ids = |edges: &[usize]| {
        edges
            .iter()
            .map(|&e| opened.index.edges.get(e).copied().ok_or_else(unread))
            .collect::<Result<Vec<_>, NotMade>>()
    };
    let picks = from
        .iter()
        .map(|sel| ids(&selected(case, i, m, record, order, sel)?))
        .collect::<Result<Vec<_>, NotMade>>()?;
    let chains = scx_lab::run::law_chains(&opened.body, &ids(edges)?, &picks, law)
        .map_err(|name| lab_refusal(i, name))?;
    match chains.as_slice() {
        [(_, law)] => Ok(law),
        _ => Err(NotMade {
            kind: "unsupported".to_string(),
            ..lab_refusal(i, "lab_no_call_law_on_each_chain")
        }),
    }
}

/// The positions in `body`'s native edge list of the record edges `edges` (through `order`),
/// as the pin's chain call takes them.
fn native_edges(body: &Body, order: &Order, edges: &[usize]) -> ops::Result<Vec<usize>> {
    ops::session::with_body("fillet_variable_chain", body, |_, b| {
        let list = b.edge_list();
        Ok(edges
            .iter()
            .filter_map(|&e| {
                let id = order.edges.get(e)?;
                list.iter().position(|x| x == id)
            })
            .collect::<Vec<usize>>())
    })
}

/// For each record face, the faces next to it across its edges.
fn neighbours(record: &Record) -> Vec<BTreeSet<usize>> {
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    let mut out = vec![BTreeSet::new(); record.faces.len()];
    for faces in &faces_of {
        for &a in faces {
            for &b in faces {
                if a != b
                    && let Some(n) = out.get_mut(a)
                {
                    n.insert(b);
                }
            }
        }
    }
    out
}

/// `body` read back from its record, its faces' origins kept: what SolidCraft gives every
/// operation. It keeps a body as its record and imports it from that (its kernel's
/// `Body::smlib`), and the native body can give another answer (`tests/booleans.rs`).
fn as_read(body: &Body) -> ops::Result<Body> {
    let (record, order) = body.to_record()?;
    let carried = body.carried::<Origins>(&order)?;
    let (read, order) = Body::from_record_unchecked(&record, true, &body.unchecked_faces()?)?;
    let tags = carried
        .faces
        .into_iter()
        .enumerate()
        .filter_map(|(f, o)| Some((Carrier::Face(f), o?)))
        .collect();
    read.attach(&order, tags)?;
    Ok(read)
}

/// The origins of the two faces of each of the record edges `edges` of `body` (`record` and
/// `order` its record now), where both carry some: what a blend of those edges joins.
fn blended_pairs(
    body: &Body,
    record: &Record,
    order: &Order,
    edges: &[usize],
) -> ops::Result<Vec<(Origins, Origins)>> {
    let carried = body.carried::<Origins>(order)?;
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); record.edges.len()];
    for (f, face) in record.faces.iter().enumerate() {
        for l in &face.loops {
            if let Loop::Edges { edges } = l {
                for e in edges {
                    if let Some(list) = faces_of.get_mut(e.edge as usize) {
                        list.push(f);
                    }
                }
            }
        }
    }
    let of = |f: usize| carried.faces.get(f).and_then(Option::as_ref).cloned();
    Ok(edges
        .iter()
        .filter_map(|&e| match faces_of.get(e).map(Vec::as_slice) {
            Some(&[a, b]) => Some((of(a)?, of(b)?)),
            _ => None,
        })
        .collect())
}

/// The origins of the faces a blend made on `body` (PF5977), by the rule scx's side applies
/// (`scx_lab::run`'s `joined_origins`): a face carrying no origin takes, for each blended edge
/// (`pairs`, from [`blended_pairs`] before the blend), the origins of that edge's two faces
/// where it lies next to a face carrying each, else those of each pair one of whose faces it
/// lies next to.
fn joined_origins(body: &Body, pairs: &[(Origins, Origins)]) -> ops::Result<()> {
    let (record, order) = body.to_record()?;
    let carried = body.carried::<Origins>(&order)?;
    let next = neighbours(&record);
    let of = |f: usize| carried.faces.get(f).and_then(Option::as_ref);
    let mut made = Vec::new();
    for f in 0..record.faces.len() {
        if of(f).is_some_and(|o| !o.0.is_empty()) {
            continue;
        }
        let near: Vec<&Origins> = next
            .get(f)
            .into_iter()
            .flatten()
            .filter_map(|&n| of(n))
            .collect();
        let both = pairs
            .iter()
            .any(|(a, b)| near.contains(&a) && near.contains(&b));
        let mut joined = BTreeSet::new();
        for (a, b) in pairs {
            let (na, nb) = (near.contains(&a), near.contains(&b));
            if (na && nb) || (!both && (na || nb)) {
                let from = a.0.iter().chain(&b.0);
                joined.extend(from.map(|&o| Origin { joined: true, ..o }));
            }
        }
        if !joined.is_empty() {
            made.push((Carrier::Face(f), Origins(joined)));
        }
    }
    if made.is_empty() {
        return Ok(());
    }
    body.attach(&order, made)
}

/// Moves the faces `p` picks of `m` ([`scx_lab::push`]): the pin's `offset_faces`, or for a
/// direct move its `transform_face`, which takes one face.
fn pushed(case: &Case, i: usize, p: &Pushed, m: &Body) -> Result<(), NotMade> {
    let (record, order) = m.to_record().map_err(|e| pin_error(i, &e))?;
    let carried = m.carried::<Origins>(&order).map_err(|e| pin_error(i, &e))?;
    let mut faces = BTreeSet::new();
    for &pick in &p.faces {
        let of = (0..record.faces.len()).map(|f| carried.faces.get(f).and_then(Option::as_ref));
        let taken = case.moves(pick, of.map(|o| o.map(|o| &o.0)));
        if taken.is_empty() {
            return Err(lab_refusal(i, "lab_no_faces"));
        }
        faces.extend(taken);
    }
    let faces: Vec<usize> = faces.into_iter().collect();
    match p.way {
        Way::Offset => {
            ops::offset::offset_faces(m, &order, &faces, p.by).map_err(|e| pin_error(i, &e))
        }
        Way::Push => {
            let ([face], [pick]) = (faces.as_slice(), p.faces.as_slice()) else {
                return Err(NotMade {
                    kind: "unsupported".to_string(),
                    ..lab_refusal(i, "lab_pin_moves_one_face")
                });
            };
            let n = outward(case, *pick).ok_or_else(|| lab_refusal(i, "lab_face_has_no_normal"))?;
            let by = n.map(|c| c * p.by);
            ops::offset::transform_face(m, &order, *face, by, [0.0; 3], [0.0, 0.0, 1.0], 0.0)
                .map(|_| ())
                .map_err(|e| pin_error(i, &e))
        }
    }
}

/// The outward normal of a primitive's named plane face.
fn outward(case: &Case, pick: Pick) -> Option<[f64; 3]> {
    let Pick::Face(node, name) = pick else {
        return None;
    };
    let (Node::Block { at, .. } | Node::Cylinder { at, .. }) = case.nodes.get(node)? else {
        return None;
    };
    let f = scx_lab::run::frame(at)?;
    let n = match name {
        FaceName::PlusX => f.x().as_vec(),
        FaceName::MinusX => -f.x().as_vec(),
        FaceName::PlusY => f.y().as_vec(),
        FaceName::MinusY => -f.y().as_vec(),
        FaceName::PlusZ => f.z().as_vec(),
        FaceName::MinusZ => -f.z().as_vec(),
        FaceName::Side => return None,
    };
    Some(n.to_array())
}

/// The nodes the pin must build: the shown one and every expectation's, with their operands.
fn needed(case: &Case) -> BTreeSet<usize> {
    let mut todo: Vec<usize> = case.expected().chain(case.shown()).collect();
    let mut need = BTreeSet::new();
    while let Some(n) = todo.pop() {
        if !need.insert(n) {
            continue;
        }
        match case.nodes.get(n) {
            Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
            Some(Node::Trim { body, tool, .. } | Node::Split { body, tool, .. }) => {
                todo.extend([*body, *tool]);
            }
            Some(Node::Blend { body, .. }) => todo.push(*body),
            Some(Node::Turned(t)) => todo.push(t.body),
            Some(Node::Moved(m)) => todo.push(m.body),
            Some(Node::Bodies(all) | Node::Stitched(all)) => todo.extend(all),
            Some(Node::Thickened(t)) => todo.push(t.body),
            Some(Node::Raised(r)) => todo.push(r.body),
            Some(Node::Shell(s)) => todo.push(s.body),
            Some(Node::Draft(d)) => todo.push(d.body),
            Some(Node::Pushed(p)) => todo.push(p.body),
            _ => {}
        }
    }
    need
}

/// A record face's surface kind, as the lab names scx's ([`scx_lab::run::surface_kind`]): a
/// ball patch is a sphere's piece, a spline a NURBS, a placed revolution, blend or sweep a
/// procedural surface. The pin records some of its cylinders as a cone of no angle (a round
/// between planes among them): a cylinder, as scx's reader opens it (PF1247).
#[must_use]
pub fn surface_kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane { .. } | Surface::PlaneThrough { .. } => "plane",
        Surface::Cylinder { .. } => "cylinder",
        Surface::Cone { half_angle, .. } if *half_angle == 0.0 => "cylinder",
        Surface::Cone { .. } => "cone",
        Surface::Sphere { .. } | Surface::BallPatch { .. } => "sphere",
        Surface::Torus { .. } => "torus",
        Surface::Spline { .. } | Surface::RationalSpline { .. } => "nurbs",
        Surface::PlacedRevolution { .. } | Surface::Blend { .. } | Surface::Sweep { .. } => {
            "procedural"
        }
    }
}

/// The pin's body read into scx: its record as the `SCBREP05` file the pin writes, read by
/// scx's reader and opened exactly.
fn read(record: Record) -> (Read, Option<OpenedIds>) {
    match open(record) {
        Ok(o) => {
            let ids = OpenedIds::of(&o.index, &o.body);
            (Read::Opened(o.body), Some(ids))
        }
        Err(why) => (Read::Refused(why), None),
    }
}

/// The pin's record as the `SCBREP05` file the pin writes, read by scx's reader and opened
/// exactly; `Err` names the stage that refused it, and for the opening its cause and the
/// record entity it names.
fn open(record: Record) -> Result<scx_import_sc::Opened, String> {
    let saved = Saved {
        solid: record,
        metadata: solidcore_record::brep::envelope::Metadata {
            version: solidcore_record::brep::envelope::VERSION,
            color: None,
            paint: None,
            boundaries: None,
            face_sources: None,
            history: None,
            preserve_boundaries: false,
        },
        runtime: Runtime {
            size: 0.0,
            coarse_missing: None,
        },
    };
    let bytes =
        encode(&saved).map_err(|e| format!("pin_encode_{}", variant_name(&format!("{e:?}"))))?;
    let file = scx_import_sc::read(&bytes, &scx_import_sc::Limits::default())
        .map_err(|e| format!("scx_read_{}", variant_name(&format!("{e:?}"))))?;
    let doc = scx_brep::Document::default();
    scx_import_sc::open(
        &file.solid,
        scx_import_sc::Trust::Exact,
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| match &e.site {
        Some(at) => format!("scx_open_{} at {at:?}: {}", e.name(), e.cause),
        None => format!("scx_open_{}: {}", e.name(), e.cause),
    })
}

/// Builds `case` on the pin and reports on its shown shape, its parts timed by `clock`
/// (seconds from any origin; time never reaches the report).
#[must_use]
pub fn run(case: &Case, clock: &dyn Fn() -> f64) -> PinRun {
    run_asked(case, Asks::NONE, true, clock)
}

/// [`run`], with what the solidcore view asks besides ([`Asks::pin_mesh`]: the pin's display
/// mesh and its faces' kinds and areas), and the pin's "Certify geometry" `certify` (PF5984):
/// the whole run, building, check, measures, record and mesh, is on this thread under it
/// (`solidcore_ops::session::certifying`). The lab runs it on for Prove and off for Sample, so
/// each mode compares the pin run as the app runs that setting.
#[must_use]
pub fn run_asked(case: &Case, asks: Asks, certify: bool, clock: &dyn Fn() -> f64) -> PinRun {
    let mut out = ops::session::certifying(certify, || run_certifying(case, asks, clock));
    out.certified = certify;
    out
}

/// The nodes the shown shape needs, built in order ([`build`]).
fn build_all(
    case: &Case,
    conversion: &mut Option<Conversion>,
    handed: &mut dyn FnMut(&Body),
) -> Built {
    let need = needed(case);
    let mut built: Built = Vec::new();
    for i in 0..case.nodes.len() {
        let r = need
            .contains(&i)
            .then(|| build(case, i, &built, conversion, handed));
        built.push(r);
    }
    built
}

fn run_certifying(case: &Case, asks: Asks, clock: &dyn Fn() -> f64) -> PinRun {
    let start = clock();
    fixes();
    let mut nurbs = None;
    let built = build_all(case, &mut nurbs, &mut |_| {});
    let mut out = PinRun {
        outcome: Outcome {
            rank: 4,
            name: "valid".to_string(),
        },
        not_made: built
            .iter()
            .find_map(|b| match b {
                Some(Err(e)) => Some(e.clone()),
                _ => None,
            })
            .or_else(|| {
                case.shown()
                    .is_none()
                    .then(|| lab_refusal(0, "lab_no_shape"))
            }),
        validity: None,
        check_error: None,
        unmet: Vec::new(),
        volume: None,
        area: None,
        counts: None,
        surfaces: BTreeMap::new(),
        tolerance: None,
        read: None,
        opened_ids: None,
        lines: Vec::new(),
        faces: Vec::new(),
        mesh: None,
        timing: PinTiming {
            build: clock() - start,
            ..PinTiming::default()
        },
        nurbs,
        certified: true,
        unchecked: Vec::new(),
    };
    if let Some(n) = &out.not_made {
        out.outcome = Outcome {
            rank: 0,
            name: n.name.clone(),
        };
        return out;
    }
    let Some(Some(Ok(body))) = case.shown().and_then(|s| built.get(s)) else {
        return out;
    };
    // read first: the check and the measures may prove what the build left unproved
    out.unchecked = body.unchecked_faces().unwrap_or_default();
    let at = clock();
    let mut report = String::new();
    // bodies side by side are checked one by one, as on scx; the lines the check names are then
    // a part's own and are left out
    let parts: Vec<&Body> = case.side_by_side().map_or_else(
        || vec![body],
        |all| {
            all.iter()
                .filter_map(|&j| built.get(j)?.as_ref()?.as_ref().ok())
                .collect()
        },
    );
    let mut validity = Validity {
        failures: 0,
        tests: Vec::new(),
    };
    for part in &parts {
        match part.check(CheckLevel::All) {
            Ok(r) => {
                validity.failures += r.failures;
                validity.tests.extend(r.failed_tests());
                if parts.len() == 1 {
                    report = r.text;
                }
            }
            Err(e) => {
                out.check_error
                    .get_or_insert_with(|| variant_name(&format!("{e:?}")));
            }
        }
    }
    if out.check_error.is_none() {
        out.validity = Some(validity);
    }
    out.timing.check = clock() - at;
    let at = clock();
    out.volume = Some(
        body.volume(VOLUME_ACCURACY)
            .map_err(|e| variant_name(&format!("{e:?}"))),
    );
    out.area = Some(
        body.area(VOLUME_ACCURACY)
            .map_err(|e| variant_name(&format!("{e:?}"))),
    );
    out.counts = body.counts().ok();
    out.tolerance = body.tolerance().ok();
    out.timing.measure = clock() - at;
    let at = clock();
    match body.to_record() {
        Ok((record, order)) => {
            for f in &record.faces {
                *out.surfaces
                    .entry(surface_kind(&f.surface).to_string())
                    .or_default() += 1;
            }
            // the check names an edge by the kernel's index; the record's order maps it
            out.lines = pin_lines(&report, |k| {
                order.edges.iter().position(|e| e.index() as usize == k)
            });
            if asks.pin_mesh {
                let at = clock();
                out.faces = record
                    .faces
                    .iter()
                    .enumerate()
                    .map(|(i, f)| PinFace {
                        kind: surface_kind(&f.surface),
                        area: body
                            .face_area(&order, i, VOLUME_ACCURACY)
                            .map_err(|e| variant_name(&format!("{e:?}"))),
                    })
                    .collect();
                out.mesh = Some(pin_mesh(&record));
                out.timing.mesh = clock() - at;
            }
            let (r, ids) = read(record);
            out.read = Some(r);
            out.opened_ids = ids;
            // the record's time is all but the pin's mesh (timed on its own)
            out.timing.record = clock() - at - out.timing.mesh;
        }
        Err(e) => {
            out.read = Some(Read::Refused(format!(
                "pin_record_{}",
                variant_name(&format!("{e:?}"))
            )));
            out.timing.record = clock() - at;
        }
    }
    let made = |n: usize| built.get(n).and_then(|b| b.as_ref()?.as_ref().ok());
    let mut contrary = false;
    for e in &case.expects {
        if let Some(a) = &e.apart
            && let (Some(x), Some(y)) = (made(e.node), made(a.to))
        {
            let seen = crate::apart::seen(x, y, &a.stand);
            contrary |= scx_lab::apart::contrary(&a.stand, &seen);
            if let Some(why) = scx_lab::apart::unmet(&a.stand, &seen) {
                out.unmet.push(format!("{} and {}: {why}", e.node, a.to));
            }
        }
    }
    if out.validity.as_ref().is_none_or(|v| v.failures > 0) {
        out.outcome = Outcome {
            rank: 1,
            name: "invalid".to_string(),
        };
    } else if !out.unmet.is_empty() {
        out.outcome = Outcome {
            rank: 2,
            name: if contrary {
                scx_lab::apart::CONTRARY
            } else {
                "differs"
            }
            .to_string(),
        };
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod tests {
    use super::*;
    use scx_lab::case::Value;

    /// What a twin's last operation is given: every face and edge a spline, and no straight
    /// edge's net longer than the edge by more than twice its tolerance. A boolean last (its
    /// cylinders came back analytic when they were read back after the switch), a round on a box, and a
    /// round on what an earlier boolean left.
    #[test]
    fn a_twins_operands_are_nets_no_longer_than_their_edges() {
        let made = "describe(\"t\", \"t\");
            let z = [0.0, 0.0, 1.0];
            let x = [1.0, 0.0, 0.0];
            let b = box(frame([0.0, 0.0, 0.0], z, x), 40.0, 20.0, 10.0);
            let c = cylinder(frame([10.0, 10.0, -1.0], z, x), 4.0, 12.0);
            let d = cylinder(frame([28.0, 10.0, -1.0], z, x), 4.0, 12.0);";
        fixes();
        let mut wrong = Vec::new();
        for (what, last, operands) in [
            ("boolean", "show(subtract(b, c));", 2),
            (
                "round",
                "show(round(b, between(face(b, \"+z\"), face(b, \"-y\")), 1.0));",
                1,
            ),
            (
                "boolean on a boolean",
                "show(subtract(subtract(b, c), d));",
                2,
            ),
            (
                "round on a boolean",
                "show(round(subtract(b, c), between(face(b, \"+z\"), face(b, \"-y\")), 1.0));",
                1,
            ),
        ] {
            let on = Value::Text("on".to_string());
            let point = [(scx_lab::case::NURBS.to_string(), on)]
                .into_iter()
                .collect();
            let case = scx_lab::load(&format!("{made}{last}"), &point).unwrap();
            let mut handed = Vec::new();
            let built = build_all(&case, &mut None, &mut |b| {
                handed.push(b.to_record().unwrap().0);
            });
            let last = built[case.shown().unwrap()].as_ref().unwrap();
            assert!(last.is_ok(), "{what}: {:?}", last.as_ref().err());
            assert_eq!(handed.len(), operands, "{what}");
            for record in handed {
                let net = |s: &Surface| {
                    matches!(s, Surface::Spline { .. } | Surface::RationalSpline { .. })
                };
                assert!(
                    record.faces.iter().all(|f| net(&f.surface)),
                    "{what}: a face is no net"
                );
                for e in &record.edges {
                    let points = match &e.curve {
                        Curve::Spline { points, .. } => points,
                        Curve::RationalSpline { .. } => continue,
                        c => panic!("{what}: an edge is no spline: {c:?}"),
                    };
                    let far = |a: [f64; 3], b: [f64; 3]| {
                        a.iter()
                            .zip(b)
                            .map(|(a, b)| (a - b) * (a - b))
                            .sum::<f64>()
                            .sqrt()
                    };
                    if let [a, b] = points[..] {
                        let [u, v] = e.vertices.map(|v| record.vertices[v as usize].point);
                        if far(a, b) > far(u, v) + 2.0 * e.tolerance {
                            wrong.push(format!(
                                "{what}: a net {} long on an edge {} long",
                                far(a, b),
                                far(u, v)
                            ));
                        }
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    }
}
