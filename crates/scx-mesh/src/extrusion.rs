// Written for solidcorex. Apache-2.0.
//! Extrusion recognition (research 78 ME4, R13, R14, R6): a closed mesh that is a straight
//! prism of a planar profile, rebuilt as that prism with its walls fitted by lines and
//! arcs, and accepted only by the two-sided distance proof.
//!
//! - **Axes by area.** Each triangle's normal, flipped into one hemisphere and keyed to
//!   [`AXIS_KEY`], votes its area for an axis. An axis is tried only when triangles face
//!   both ways along it (an extrusion has two caps), largest area first. Every such axis
//!   is tried: there is no top-16 cap; the work is charged to the budget instead, and an
//!   axis that is not an extrusion's ends at its first wrong triangle.
//! - **The straight-extrusion predicate.** The caps are the triangles all of whose corners
//!   lie within the resolution of the two cap heights (taken from the axis's own
//!   triangles). Every other triangle is a wall: between the caps, and its projection
//!   along the axis no thicker than the fit's deviation (twice its area over its longest
//!   side). A ledge, a taper past the fit or a twist is the first wall that is not.
//! - **The profile.** The lower cap's boundary edges (its triangles' edges whose reverse
//!   is not one of them) are chained into loops by vertex, each vertex starting one
//!   boundary edge at most. Each loop is projected along the axis and fitted: a whole
//!   circle, else its collinear runs removed and its circular runs replaced by arcs, the
//!   rest kept as lines.
//! - **Side vertices against the profile, by the box tree.** Every wall vertex (the upper
//!   cap's boundary among them) must lie within the deviation of a fitted segment. The
//!   candidates are the segments whose boxes lie within the deviation of the vertex,
//!   from `scx_algo`'s box tree: the pin tests every side vertex against every boundary
//!   segment (`MR/mod.rs:549`, O(V·S), capped at 32M).
//! - **Nesting by the box tree.** Each loop's depth is the parity of a ray from one of its
//!   vertices across the other loops' raw segments, the crossed segments being the box
//!   tree's candidates for the ray's box, decided by the exact orientation test. Even
//!   depth is a region's outer loop and odd depth a hole of the deepest loop round it.
//!   The fitted loops are then certified by [`Region::new`] (no two segments cross or
//!   touch, every hole inside its outer loop), which replaces the pin's pairwise planar
//!   Booleans (`certify_nesting`, O(L²) with a 16M cap and 50 loops at most).
//! - **The prism by MK14** ([`scx_make::prism`]), between the two cap heights along the
//!   axis, one solid per region; its faces follow from the profile: two caps and a wall
//!   per segment.
//! - **Acceptance by ME11** ([`prove_fit`], R13). [`Proof::Proven`] and [`Proof::Unproven`]
//!   are found, the proof in the result; [`Proof::Exceeds`] is not this form. The pin's
//!   volume test is dropped.
//! - **"Not this form" is typed** ([`NotExtrusion`], R14); any error stops the operation.
//!   The pin's caps that give up quietly (`MAX_BOUNDARY`, `MAX_LOOPS`, the 32M and 16M work
//!   caps, the 4M refit cap) are not ported: the work is charged to the operation's budget
//!   and running out stops it with [`MeshError::Exhausted`].
//!
//! Units of work charged: one per triangle classified, boundary edge chained, point fitted
//! (each time a run is tried), box-tree candidate tested and ray candidate decided.

use core::cmp::Ordering;
use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::op::Cx;
use scx_make::{Made, MakeError, PrismFaces, Span, Unsupported, prism};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, cos};
use scx_num::frame::{Frame, Sense};
use scx_num::predicates::orient2d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};

use crate::distance::{Fit, Proof, prove_fit};
use crate::error::{MeshError, MeshRefusal};
use crate::mesh::{TriMesh, TriangleId, VertexId};

/// Normals whose coordinates round to the same multiple of `1 / AXIS_KEY` share an axis
/// (the pin's key, `MR/mod.rs:143`).
pub const AXIS_KEY: f64 = 1e7;

/// The largest step between neighbouring points about a fitted circle's centre: a whole
/// circle needs at least 12 points, so a coarse polygon is never rounded (the pin's
/// `PI / 6`).
const MAX_STEP: f64 = PI / 6.0;

/// Rounding in a step's angle: a regular 12-gon's steps are `MAX_STEP` up to `atan2`'s
/// rounding (the pin's `1e-8`, here nearer the arithmetic).
const STEP_SLACK: f64 = 1e-9;

/// The fewest points an arc is fitted through: four steps, so a polygon's corner is not an
/// arc (the pin's).
const MIN_ARC_POINTS: usize = 5;

/// How many resolutions a point may lie off a fitted circle and still be on it: the
/// mesh's own rounding (f32 input, a transform), not the fit's deviation, which bounds
/// the chords (the pin's `3ε`; its arcs took `5ε`).
const ON_CIRCLE: f64 = 3.0;

/// What a recognition found: the form, or why the mesh is not it (R14).
#[derive(Debug, Clone, PartialEq)]
pub enum Recognised<T, W> {
    /// The mesh is this form.
    Found(T),
    /// The mesh is not this form.
    NotRecognised {
        /// Why not.
        why: W,
    },
}

/// A recognised extrusion.
#[derive(Debug, Clone)]
pub struct Extruded {
    /// The prism and its faces by region: two caps and a wall per profile segment.
    pub made: Made<PrismFaces>,
    /// The profile's plane: the regions lie in its `x, y` plane and the prism runs along
    /// its z axis, the axis whose triangles cap the mesh's top.
    pub frame: Frame,
    /// The cap heights along the frame's z axis.
    pub span: Span,
    /// The two-sided proof against the mesh: [`Proof::Proven`] within the fit, or
    /// [`Proof::Unproven`], stating no deviation.
    pub proof: Proof,
}

/// Why a mesh is not an extrusion, for the axis of largest area tried (R14).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotExtrusion {
    /// No direction has triangles facing both ways along it: there are no two caps.
    NoCaps,
    /// The caps are not apart along the axis by more than the resolution, the upper below
    /// the lower.
    Flat,
    /// A triangle that is neither a cap nor a wall: outside the caps' heights, or thicker
    /// than the deviation seen along the axis.
    Side {
        /// The triangle.
        triangle: TriangleId,
    },
    /// The lower cap's boundary passes a vertex more than once.
    Boundary {
        /// The vertex.
        vertex: VertexId,
    },
    /// A wall vertex farther than the deviation from the fitted profile: the walls are not
    /// one profile swept straight.
    OffProfile {
        /// The vertex.
        vertex: VertexId,
    },
    /// A vertex of one boundary loop lies on another loop: nesting is not decided.
    LoopsMeet {
        /// The vertex.
        vertex: VertexId,
    },
    /// The fitted loops are not a profile (`scx_planar`'s cause): a fit that crosses or
    /// touches another loop, a hole outside its outer loop.
    Profile(PlanarError),
    /// Two regions of the profile meet (MK14's cause, by region index).
    RegionsMeet {
        /// The lesser region.
        first: usize,
        /// The greater region.
        second: usize,
    },
    /// The two caps' outlines do not match (a cap-matching read of a mesh that is at most the
    /// extrusion, [`Sides::Any`]).
    CapsDiffer,
    /// The prism lies farther than the fit from the mesh (ME11).
    Exceeds {
        /// A certified lower bound above the deviation.
        at_least: Length,
    },
}

/// The mesh as the extrusion of a planar profile, the profile's loops fitted by lines and
/// arcs within `fit` and the prism accepted by the two-sided proof (research 78 ME4).
///
/// The axes are tried largest area first; the first extrusion found is returned. When none
/// is, the cause is the one for the axis of largest area.
///
/// The work is charged to one budget from `cx` ([`Cx::budget`]), the proof's included.
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`] for a deviation below the resolution or not
///   finite; [`MeshRefusal::OpenEdge`] for a mesh that is not closed.
/// - [`MeshError::Exhausted`] when the budget runs out before the form is decided, and
///   [`MeshError::Stopped`] for a stop.
/// - [`MeshError::Make`] for a prism MK14 does not finish other than by regions meeting;
///   those of [`prove_fit`].
pub fn extrusion(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
) -> Result<Recognised<Extruded, NotExtrusion>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    let mut budget = cx.budget();
    extrusion_on(mesh, fit, cx, &mut budget)
}

/// [`extrusion`] of a closed mesh and a checked fit, charged to `budget` (shoulder parts
/// and [`crate::reconstruct`] share one budget over every form and piece).
pub(crate) fn extrusion_on(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Extruded, NotExtrusion>, MeshError> {
    Ok(match extrusion_proven(mesh, fit, cx, budget)? {
        Recognised::Found((swept, proof)) => Recognised::Found(Extruded {
            made: swept.made,
            frame: swept.frame,
            span: swept.span,
            proof,
        }),
        Recognised::NotRecognised { why } => Recognised::NotRecognised { why },
    })
}

/// [`extrusion_on`] with the prism's section kept: the swept prism and its proof (shoulder
/// parts reads the section's arcs against the cuts that bound a piece).
pub(crate) fn extrusion_proven(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<(Swept, Proof), NotExtrusion>, MeshError> {
    first_axis(mesh, fit, cx, budget, |swept, budget| {
        let proof = prove_fit(mesh, &swept.made.body, fit, cx.doc, budget, cx.stop)?;
        if let Proof::Exceeds { at_least } = proof {
            return Ok(Err(NotExtrusion::Exceeds { at_least }));
        }
        Ok(Ok((swept, proof)))
    })
}

/// The prism of the first axis whose mesh passes the straight-extrusion predicate and
/// whose fitted profile MK14 builds, with no proof: for shoulder parts' pieces, whose union
/// is proven against the whole mesh instead (research 78 ME6).
pub(crate) fn extrusion_unproven(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Swept, NotExtrusion>, MeshError> {
    first_axis(mesh, fit, cx, budget, |swept, _| Ok(Ok(swept)))
}

/// What a mesh may hold between the two caps of a prism read along an axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Sides {
    /// Only the straight walls of the caps' section: the mesh is the extrusion.
    Walls,
    /// Anything: the mesh is at most the extrusion (the pin's `Sides::Any`, which
    /// [`crate::crossed`] intersects with others). The caps' outlines must match.
    Any,
}

/// A prism recognised along one axis, before any proof.
#[derive(Debug, Clone)]
pub(crate) struct Swept {
    pub(crate) made: Made<PrismFaces>,
    pub(crate) frame: Frame,
    pub(crate) span: Span,
    /// The section's regions, in the frame's plane.
    pub(crate) regions: Vec<Region>,
    /// The zone its caps were read within (mm): the resolution's, widened by the mesh's
    /// rounding and the axis's turn ([`rounding`]).
    pub(crate) zone: f64,
}

/// The prism along `axis` of a mesh that is at most the extrusion of its two matching end
/// caps, with no proof ([`Sides::Any`]).
pub(crate) fn cap_prism(
    mesh: &TriMesh,
    normal: AxisNormal,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Swept, NotExtrusion>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let tol = Tol {
        zone,
        deviation: fit.deviation.mm(),
    };
    let AxisNormal { normal, turn } = normal;
    let tris = mesh.triangles();
    // The caps are the triangles at the mesh's two extreme heights along the axis, every
    // corner within the zone the caps are read in (widened by the rounding, as `along` reads
    // them) of the highest or the lowest vertex, whichever way they face (the pin's `prism`).
    // PF2695: the first triangle merely facing each way could be a wall's, below the top:
    // a bore's wall faces up all along its lower half, and the levels read from it were
    // upside down (`Flat`), so the pin's own bored blocks found too few axes to cross.
    charge(budget, mesh.positions().len() + tris.len())?;
    let zone = zone + rounding(mesh, turn);
    let height = |p: Point3| (p - Point3::ORIGIN).dot(normal);
    let (lo, hi) = mesh
        .positions()
        .iter()
        .map(|&p| height(p))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
            (lo.min(h), hi.max(h))
        });
    let at = |level: f64| {
        tris.iter().position(|t| {
            corners(mesh, t).is_some_and(|c| c.iter().all(|&p| (height(p) - level).abs() <= zone))
        })
    };
    let (Some(up), Some(down)) = (at(hi), at(lo)) else {
        return Ok(Recognised::NotRecognised {
            why: NotExtrusion::NoCaps,
        });
    };
    let axis = Axis {
        normal,
        area: 0.0,
        up,
        down,
        turn,
    };
    along(mesh, &axis, tol, Sides::Any, cx, budget)
}

/// The axes tried largest area first, each prism found handed to `accept`; the first it
/// accepts is returned, else the cause for the axis of largest area.
fn first_axis<T>(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    mut accept: impl FnMut(Swept, &mut Budget) -> Result<Result<T, NotExtrusion>, MeshError>,
) -> Result<Recognised<T, NotExtrusion>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    let axes = axes(mesh, budget, cx.stop)?;
    let mut first = None;
    for axis in &axes {
        let tol = Tol { zone, deviation };
        let why = match along(mesh, axis, tol, Sides::Walls, cx, budget)? {
            Recognised::Found(swept) => match accept(swept, budget)? {
                Ok(found) => return Ok(Recognised::Found(found)),
                Err(why) => why,
            },
            Recognised::NotRecognised { why } => why,
        };
        first.get_or_insert(why);
    }
    Ok(Recognised::NotRecognised {
        why: first.unwrap_or(NotExtrusion::NoCaps),
    })
}

/// The resolution and the fit's deviation (mm).
#[derive(Clone, Copy)]
struct Tol {
    zone: f64,
    deviation: f64,
}

/// A candidate axis's unit normal and how far it may be turned from the true one.
#[derive(Debug, Clone, Copy)]
pub(crate) struct AxisNormal {
    pub(crate) normal: Vec3,
    /// The sine of the largest angle between `normal` and the axis the mesh's unrounded
    /// triangles give: 0 for an exact mesh ([`TriMesh::accuracy`] 0).
    pub(crate) turn: f64,
}

/// The unit normals of the candidate axes, largest area first (each has triangles facing both
/// ways).
pub(crate) fn axis_normals(
    mesh: &TriMesh,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<AxisNormal>, MeshError> {
    Ok(axes(mesh, budget, stop)?
        .into_iter()
        .map(|a| AxisNormal {
            normal: a.normal,
            turn: a.turn,
        })
        .collect())
}

/// A candidate axis: a unit normal, the area voting for it, a triangle facing each way, and
/// the sine of the angle the mesh's rounding may have turned the normal by (0 when exact).
struct Axis {
    normal: Vec3,
    area: f64,
    up: usize,
    down: usize,
    turn: f64,
}

fn charge(budget: &mut Budget, work: usize) -> Result<(), MeshError> {
    budget.charge(work as u64).map_err(MeshError::Exhausted)
}

fn poll(stop: &Stop) -> Result<(), MeshError> {
    stop.check().map_err(|_| MeshError::Stopped)
}

fn corners(mesh: &TriMesh, t: &[VertexId; 3]) -> Option<[Point3; 3]> {
    let p = mesh.positions();
    Some([
        *p.get(t[0].index())?,
        *p.get(t[1].index())?,
        *p.get(t[2].index())?,
    ])
}

/// The axes by area, largest first, each with triangles facing both ways.
///
/// An exact mesh's votes are keyed to [`AXIS_KEY`]. A mesh that carries an accuracy
/// ([`TriMesh::accuracy`]) has normals the rounding turns by far more than the key (an `f32`
/// coordinate of 300 moves by 1.5e-5), so one true axis splits over many keys, and none
/// may have triangles facing both ways. Its votes are then joined, largest area first, where
/// their largest triangles' normals lie within the sum of the turns the rounding allows
/// them ([`spread`]); each joined axis is the direction of its triangles' summed area
/// vectors, turned from the true one by at most [`Voters::turn`].
fn axes(mesh: &TriMesh, budget: &mut Budget, stop: &Stop) -> Result<Vec<Axis>, MeshError> {
    struct Vote {
        normal: Vec3,
        largest: f64,
        /// The turn the rounding allows the largest triangle's normal ([`spread`]).
        spread: f64,
        area: f64,
        up: Option<usize>,
        down: Option<usize>,
        /// Rounded meshes only: the triangles, each with whether it was turned over.
        voters: Voters,
    }
    let acc = mesh.accuracy().mm();
    let rounded = acc > 0.0;
    poll(stop)?;
    let mut votes: BTreeMap<[i64; 3], Vote> = BTreeMap::new();
    for (i, t) in mesh.triangles().iter().enumerate() {
        charge(budget, 1)?;
        let Some([a, b, c]) = corners(mesh, t) else {
            continue;
        };
        // A triangle of no area has no normal and votes for nothing.
        let Some((twice, n)) = (b - a).cross(c - a).length_and_unit() else {
            continue;
        };
        let n = n.as_vec();
        let key = n.map(|x| (x * AXIS_KEY).round() as i64);
        let up = key.x > 0 || (key.x == 0 && (key.y > 0 || (key.y == 0 && key.z > 0)));
        let (n, key) = if up {
            (n, [key.x, key.y, key.z])
        } else {
            (-n, [-key.x, -key.y, -key.z])
        };
        let v = votes.entry(key).or_insert_with(|| Vote {
            normal: n,
            largest: 0.0,
            spread: 0.0,
            area: 0.0,
            up: None,
            down: None,
            voters: Voters::default(),
        });
        // The largest triangle's normal: the least rounded.
        if twice > v.largest {
            v.largest = twice;
            v.normal = n;
            if rounded {
                v.spread = spread([a, b, c], twice, acc);
            }
        }
        v.area += twice;
        if rounded {
            v.voters.list.push((i, !up));
        }
        if up {
            v.up.get_or_insert(i);
        } else {
            v.down.get_or_insert(i);
        }
    }
    let mut votes: Vec<Vote> = votes.into_values().collect();
    // perf: joining a rounded mesh's votes gives it the candidate axes its unrounded mesh has
    // (267 on the plain f32 bored block, where split keys had hidden many): the plain f32
    // crossing test costs 5.68G -> 8.87G instructions (PF1831; slow-down declared).
    if rounded {
        // Stable: equal areas keep the keys' order.
        votes.sort_by(|a, b| b.area.total_cmp(&a.area));
        let mut kept: Vec<Vote> = Vec::new();
        for v in votes {
            charge(budget, kept.len())?;
            match kept
                .iter_mut()
                .find(|k| k.normal.cross(v.normal).length() <= k.spread + v.spread)
            {
                Some(k) => {
                    let flip = k.normal.dot(v.normal) < 0.0;
                    let (up, down) = if flip { (v.down, v.up) } else { (v.up, v.down) };
                    // Each way's first triangle, as one vote keeps it.
                    k.up = first_of(k.up, up);
                    k.down = first_of(k.down, down);
                    k.area += v.area;
                    k.voters
                        .list
                        .extend(v.voters.list.iter().map(|&(t, over)| (t, over != flip)));
                }
                None => kept.push(v),
            }
        }
        votes = kept;
    }
    let mut axes: Vec<Axis> = Vec::with_capacity(votes.len());
    for v in votes {
        let (Some(up), Some(down)) = (v.up, v.down) else {
            continue;
        };
        let (normal, turn) = if rounded {
            charge(budget, v.voters.list.len())?;
            // An axis the rounding leaves undetermined is no axis.
            match v.voters.direction(mesh, acc) {
                Some((n, turn)) if turn < 1.0 => (n, turn),
                _ => continue,
            }
        } else {
            (v.normal, 0.0)
        };
        axes.push(Axis {
            normal,
            area: v.area,
            up,
            down,
            turn,
        });
    }
    // Stable: equal areas keep the keys' order.
    axes.sort_by(|a, b| b.area.total_cmp(&a.area));
    Ok(axes)
}

/// The lower of two triangle indices, either absent.
fn first_of(a: Option<usize>, b: Option<usize>) -> Option<usize> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// The sine of the largest turn that moving each corner of a triangle by up to `acc` in
/// each coordinate (`sqrt 3 acc` in all) can give its normal, `twice` its doubled area. The
/// cross product `(b - a) x (c - a)` moves by at most `2e (|b - a| + |c - a|) + 4 e^2`, and
/// a vector of length `twice` moved by `d` turns by an angle whose sine is at most
/// `d / twice`. The perimeter bounds the two sides.
fn spread([a, b, c]: [Point3; 3], twice: f64, acc: f64) -> f64 {
    let e = 3f64.sqrt() * acc;
    let perimeter = a.distance(b) + b.distance(c) + c.distance(a);
    (2.0 * e * perimeter + 4.0 * e * e) / twice
}

/// The triangles voting for one axis of a rounded mesh, each with whether it was turned
/// over into the axis's hemisphere.
#[derive(Default)]
struct Voters {
    list: Vec<(usize, bool)>,
}

impl Voters {
    /// The direction of the voters' summed area vectors (each turned over as voted), and
    /// the sine of the largest angle between it and the direction the same triangles give
    /// with every coordinate moved back by up to `acc`.
    ///
    /// The sum of a set of triangles' area vectors is the integral over its boundary (the
    /// edges no other voter runs the other way), `sum p_i x p_j` over those edges: interior
    /// edges cancel exactly. Moving each vertex by `e = sqrt 3 acc` moves it by at most
    /// `2 e L + E e^2`, `L` the boundary's length and `E` its edges (grouping each vertex's
    /// terms, its in and out edges pair up). The `f64` sum adds at most `(n + 3) u` times
    /// the sum of `|b - a| |c - a|` over the `n` voters. A sum `S` moved by `d` turns by at
    /// most `asin(d / |S|)`.
    fn direction(&self, mesh: &TriMesh, acc: f64) -> Option<(Vec3, f64)> {
        let e = 3f64.sqrt() * acc;
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        let mut size = 0.0;
        // Each voter's edges as the vote runs them: (low, high, +1 low to high, else -1).
        let mut edges: Vec<(u32, u32, i32)> = Vec::with_capacity(self.list.len() * 3);
        for &(i, over) in &self.list {
            let t = mesh.triangles().get(i)?;
            let [a, b, c] = corners(mesh, t)?;
            let cross = (b - a).cross(c - a);
            sum = if over { sum - cross } else { sum + cross };
            size += (b - a).length() * (c - a).length();
            let t = if over { [t[0], t[2], t[1]] } else { *t };
            for (p, q) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                edges.push((p.0.min(q.0), p.0.max(q.0), if p < q { 1 } else { -1 }));
            }
        }
        edges.sort_unstable();
        let (mut length, mut count) = (0.0, 0.0);
        for group in edges.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
            let Some(&(lo, hi, _)) = group.first() else {
                continue;
            };
            let net = f64::from(group.iter().map(|g| g.2).sum::<i32>().abs());
            if net > 0.0 {
                let p = mesh.positions();
                let (Some(&a), Some(&b)) = (p.get(lo as usize), p.get(hi as usize)) else {
                    return None;
                };
                length += net * a.distance(b);
                count += net;
            }
        }
        let n = self.list.len() as f64;
        let moved = 2.0 * e * length + count * e * e + (n + 3.0) * f64::EPSILON * size;
        let (s, unit) = sum.length_and_unit()?;
        Some((unit.as_vec(), moved / s))
    }
}

/// How far apart along the axis two points of one cap plane may read, and across it the
/// two ends of one straight wall line (mm): each point moved by `sqrt 3` times the mesh's
/// accuracy, plus the axis's `turn` (a sine) across the mesh's diagonal. 0 for an exact
/// mesh and an exact axis, so the zone tests are the resolution's as before.
fn rounding(mesh: &TriMesh, turn: f64) -> f64 {
    let acc = mesh.accuracy().mm();
    if acc == 0.0 && turn == 0.0 {
        return 0.0;
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in mesh.positions() {
        for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(c);
                *h = h.max(c);
            }
        }
    }
    let diagonal = lo
        .iter()
        .zip(&hi)
        .map(|(l, h)| (h - l) * (h - l))
        .sum::<f64>()
        .sqrt();
    let tan = turn / (1.0 - turn * turn).sqrt();
    2.0 * 3f64.sqrt() * acc + diagonal * tan
}

/// A hint for the frame's x axis: the world axis least along `n`.
pub(crate) fn hint(n: Vec3) -> Vec3 {
    let (x, y, z) = (n.x.abs(), n.y.abs(), n.z.abs());
    if x <= y && x <= z {
        Vec3::X
    } else if y <= z {
        Vec3::Y
    } else {
        Vec3::Z
    }
}

/// A triangle's role along an axis.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    Lower,
    Upper,
    Wall,
}

/// The projection along an axis: the frame and each vertex's plane point and height.
struct Projection {
    frame: Frame,
    flat: Vec<Point2>,
    height: Vec<f64>,
}

impl Projection {
    fn new(mesh: &TriMesh, origin: Point3, frame: Frame) -> Self {
        let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
        let (flat, height) = mesh
            .positions()
            .iter()
            .map(|&p| {
                let d = p - origin;
                (Point2::new(d.dot(x), d.dot(y)), d.dot(z))
            })
            .unzip();
        Self {
            frame,
            flat,
            height,
        }
    }

    fn at(&self, v: VertexId) -> Point2 {
        self.flat
            .get(v.index())
            .copied()
            .unwrap_or(Point2::new(0.0, 0.0))
    }

    fn h(&self, v: VertexId) -> f64 {
        self.height.get(v.index()).copied().unwrap_or(f64::NAN)
    }
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The prism along one axis, before its proof, or why not.
fn along(
    mesh: &TriMesh,
    axis: &Axis,
    tol: Tol,
    sides: Sides,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Swept, NotExtrusion>, MeshError> {
    let not = |why| Ok(Recognised::NotRecognised { why });
    poll(cx.stop)?;
    let tris = mesh.triangles();
    let (Some(up), Some(down)) = (tris.get(axis.up), tris.get(axis.down)) else {
        return not(NotExtrusion::NoCaps);
    };
    let Some(&origin) = mesh.positions().get(up[0].index()) else {
        return not(NotExtrusion::NoCaps);
    };
    let Some(frame) = Frame::new(origin, axis.normal, hint(axis.normal)) else {
        return not(NotExtrusion::NoCaps);
    };
    // Heights along the frame's (rounded) z axis, from the origin, a vertex of the upper cap.
    let proj = Projection::new(mesh, origin, frame);
    // A rounded mesh's caps and walls read within its rounding too.
    let tol = Tol {
        zone: tol.zone + rounding(mesh, axis.turn),
        ..tol
    };
    let (lo, hi) = (proj.h(down[0]), proj.h(up[0]));
    if hi - lo <= tol.zone {
        return not(NotExtrusion::Flat);
    }
    // The straight-extrusion predicate.
    let mut roles = Vec::with_capacity(tris.len());
    for (i, t) in tris.iter().enumerate() {
        charge(budget, 1)?;
        let hs = t.map(|v| proj.h(v));
        let role = if hs.iter().all(|h| (h - lo).abs() <= tol.zone) {
            Role::Lower
        } else if hs.iter().all(|h| (h - hi).abs() <= tol.zone) {
            Role::Upper
        } else if sides == Sides::Any {
            Role::Wall
        } else {
            let between = hs.iter().all(|&h| h >= lo - tol.zone && h <= hi + tol.zone);
            let [a, b, c] = t.map(|v| proj.at(v));
            let longest = a.distance(b).max(b.distance(c)).max(c.distance(a));
            let twice = cross(b - a, c - a).abs();
            if !(between && twice <= tol.deviation * longest) {
                return not(NotExtrusion::Side {
                    triangle: TriangleId(i as u32),
                });
            }
            Role::Wall
        };
        roles.push(role);
    }
    poll(cx.stop)?;
    // The lower cap's boundary loops.
    let raw = match boundary(mesh, &roles, Role::Lower, budget)? {
        Ok(loops) => loops,
        Err(why) => return not(why),
    };
    if raw.is_empty() {
        return not(NotExtrusion::NoCaps);
    }
    let points: Vec<Vec<Point2>> = raw
        .iter()
        .map(|l| l.iter().map(|&v| proj.at(v)).collect())
        .collect();
    if sides == Sides::Any {
        // the upper cap's outline is the lower's, within the zone, collinear nodes aside
        let upper = match boundary(mesh, &roles, Role::Upper, budget)? {
            Ok(loops) => loops,
            Err(why) => return not(why),
        };
        let upper: Vec<Vec<Point2>> = upper
            .iter()
            .map(|l| l.iter().rev().map(|&v| proj.at(v)).collect())
            .collect();
        if !caps_match(&points, &upper, tol.zone, budget)? {
            return not(NotExtrusion::CapsDiffer);
        }
    }
    let mut fitted = Vec::with_capacity(points.len());
    for p in &points {
        fitted.push(fit_loop(p, tol.deviation, tol.zone, budget)?);
    }
    poll(cx.stop)?;
    // Every wall vertex near the fitted profile.
    if sides == Sides::Walls
        && let Some(vertex) = off_profile(mesh, &roles, &proj, &fitted, tol.deviation, budget)?
    {
        return not(NotExtrusion::OffProfile { vertex });
    }
    // Nesting by the raw loops: a fit cannot change which loop is a hole.
    let depth = match nesting(&raw, &points, budget)? {
        Ok(d) => d,
        Err(vertex) => return not(NotExtrusion::LoopsMeet { vertex }),
    };
    let res = cx.doc.resolution();
    let mut regions = Vec::new();
    for (i, d) in depth.iter().enumerate() {
        if d.depth % 2 == 1 {
            continue;
        }
        let Some(outer) = fitted.get(i) else {
            continue;
        };
        let holes: Vec<Vec<Segment>> = depth
            .iter()
            .zip(&fitted)
            .filter(|(h, _)| h.parent == Some(i))
            .map(|(_, f)| f.clone())
            .collect();
        match Region::new(outer.clone(), holes, res) {
            Ok(r) => regions.push(r),
            Err(e) => return not(NotExtrusion::Profile(e)),
        }
    }
    poll(cx.stop)?;
    let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
    let made = match prism(&regions, &proj.frame, span, cx) {
        Ok(m) => m,
        Err(MakeError::Unsupported(
            Unsupported::RegionsMeet { first, second }
            | Unsupported::RegionsTouch { first, second },
        )) => {
            return not(NotExtrusion::RegionsMeet { first, second });
        }
        Err(MakeError::Unsupported(Unsupported::Profile(e))) => {
            return not(NotExtrusion::Profile(e));
        }
        Err(e) => return Err(MeshError::Make(Box::new(e))),
    };
    Ok(Recognised::Found(Swept {
        made,
        frame: proj.frame,
        span,
        regions,
        zone: tol.zone,
    }))
}

/// A closed loop of points with every vertex within `slack` of the line through its
/// neighbours removed, until none is (the pin's cap `simplify`: clipping a triangle at a shoulder
/// can leave different collinear nodes on the two caps).
fn straightened(
    loop_points: &[Point2],
    slack: f64,
    budget: &mut Budget,
) -> Result<Vec<Point2>, MeshError> {
    let mut pts = loop_points.to_vec();
    let mut i = 0;
    let mut quiet = 0;
    while pts.len() > 3 && quiet < pts.len() {
        charge(budget, 1)?;
        let n = pts.len();
        let at = i % n;
        let (Some(&a), Some(&p), Some(&b)) = (
            pts.get((at + n - 1) % n),
            pts.get(at),
            pts.get((at + 1) % n),
        ) else {
            break;
        };
        let d = b - a;
        let len = d.length();
        let off = if len > 0.0 {
            cross(d, p - a).abs() / len
        } else {
            f64::INFINITY
        };
        let along = (p - a).dot(d);
        if off <= slack && along >= 0.0 && along <= len * len {
            pts.remove(at);
            quiet = 0;
        } else {
            i += 1;
            quiet += 1;
        }
    }
    Ok(pts)
}

/// Whether two sets of cap outlines are the same loops within `zone`, each loop's collinear
/// nodes aside and its start anywhere.
fn caps_match(
    lower: &[Vec<Point2>],
    upper: &[Vec<Point2>],
    zone: f64,
    budget: &mut Budget,
) -> Result<bool, MeshError> {
    let slack = zone * 3.0;
    let mut a = Vec::with_capacity(lower.len());
    for l in lower {
        a.push(straightened(l, slack, budget)?);
    }
    let mut b = Vec::with_capacity(upper.len());
    for l in upper {
        b.push(straightened(l, slack, budget)?);
    }
    if a.len() != b.len() {
        return Ok(false);
    }
    for l in &a {
        let mut found = None;
        for (k, m) in b.iter().enumerate() {
            if m.len() != l.len() {
                continue;
            }
            charge(budget, m.len() * m.len())?;
            let n = m.len();
            let same = (0..n).any(|r| {
                l.iter()
                    .enumerate()
                    .all(|(j, q)| m.get((j + r) % n).is_some_and(|w| q.distance(*w) <= zone))
            });
            if same {
                found = Some(k);
                break;
            }
        }
        match found {
            Some(k) => {
                b.swap_remove(k);
            }
            None => return Ok(false),
        }
    }
    Ok(true)
}

/// The lower cap's boundary loops, by vertex, each from its least vertex; or why the
/// boundary is not simple loops.
fn boundary(
    mesh: &TriMesh,
    roles: &[Role],
    cap: Role,
    budget: &mut Budget,
) -> Result<Result<Vec<Vec<VertexId>>, NotExtrusion>, MeshError> {
    let mut edges: Vec<(u32, u32)> = mesh
        .triangles()
        .iter()
        .zip(roles)
        .filter(|(_, r)| **r == cap)
        .flat_map(|(t, _)| [(t[0].0, t[1].0), (t[1].0, t[2].0), (t[2].0, t[0].0)])
        .collect();
    charge(budget, edges.len())?;
    edges.sort_unstable();
    let n = mesh.positions().len();
    let mut next: Vec<Option<u32>> = vec![None; n];
    for &(a, b) in &edges {
        if edges.binary_search(&(b, a)).is_ok() {
            continue;
        }
        let Some(slot) = next.get_mut(a as usize) else {
            continue;
        };
        if slot.is_some() {
            return Ok(Err(NotExtrusion::Boundary {
                vertex: VertexId(a),
            }));
        }
        *slot = Some(b);
    }
    // A closed chain's every vertex starts one edge and ends one, so following `next`
    // from any start returns to it.
    let mut seen = vec![false; n];
    let mut loops = Vec::new();
    for start in 0..n {
        if seen.get(start).copied().unwrap_or(true) || next.get(start).copied().flatten().is_none()
        {
            continue;
        }
        let mut chain = Vec::new();
        let mut at = start as u32;
        loop {
            charge(budget, 1)?;
            let Some(s) = seen.get_mut(at as usize) else {
                break;
            };
            if *s {
                break;
            }
            *s = true;
            chain.push(VertexId(at));
            let Some(b) = next.get(at as usize).copied().flatten() else {
                return Ok(Err(NotExtrusion::Boundary {
                    vertex: VertexId(at),
                }));
            };
            at = b;
        }
        if at as usize != start {
            return Ok(Err(NotExtrusion::Boundary {
                vertex: VertexId(at),
            }));
        }
        loops.push(chain);
    }
    Ok(Ok(loops))
}

/// A segment's box: a line's ends, an arc's whole circle.
fn segment_box(s: &Segment) -> Option<Extent2d> {
    match *s {
        Segment::Line { start, end } => Extent2d::spanning(start, end),
        Segment::Arc { centre, start, .. } => {
            let r = centre.distance(start);
            Extent2d::from_bounds(centre.x - r, centre.y - r, centre.x + r, centre.y + r)
        }
        Segment::Circle { centre, radius, .. } => Extent2d::from_bounds(
            centre.x - radius,
            centre.y - radius,
            centre.x + radius,
            centre.y + radius,
        ),
        _ => None,
    }
}

/// The distance from `p` to a segment.
pub(crate) fn segment_distance(s: &Segment, p: Point2) -> f64 {
    match *s {
        Segment::Line { start, end } => {
            let d = end - start;
            let l2 = d.dot(d);
            let t = if l2 > 0.0 {
                ((p - start).dot(d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            p.distance(start + d * t)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (u, w, v) = (start - centre, end - centre, p - centre);
            // Angles from the start in the arc's sense, in [0, TAU).
            let turn = |a: Vec2| {
                let t = atan2(sense.sign() * cross(u, a), u.dot(a));
                if t < 0.0 { t + TAU } else { t }
            };
            if turn(v) <= turn(w) {
                (v.length() - u.length()).abs()
            } else {
                p.distance(start).min(p.distance(end))
            }
        }
        Segment::Circle { centre, radius, .. } => (p.distance(centre) - radius).abs(),
        _ => f64::INFINITY,
    }
}

/// The first wall vertex farther than `deviation` from every fitted segment, the
/// candidates from the box tree.
fn off_profile(
    mesh: &TriMesh,
    roles: &[Role],
    proj: &Projection,
    fitted: &[Vec<Segment>],
    deviation: f64,
    budget: &mut Budget,
) -> Result<Option<VertexId>, MeshError> {
    let segments: Vec<&Segment> = fitted.iter().flatten().collect();
    let mut boxes = Vec::with_capacity(segments.len());
    for s in &segments {
        let Some(b) = segment_box(s) else {
            return Ok(Some(VertexId(0)));
        };
        boxes.push(b);
    }
    let tree = BoxTree::new(&boxes);
    let mut space = Overlaps::new();
    let mut seen = vec![false; mesh.positions().len()];
    for (t, _) in mesh
        .triangles()
        .iter()
        .zip(roles)
        .filter(|(_, r)| **r == Role::Wall)
    {
        for &v in t {
            let Some(s) = seen.get_mut(v.index()) else {
                continue;
            };
            if *s {
                continue;
            }
            *s = true;
            let p = proj.at(v);
            let Some(q) = Extent2d::from_point(p) else {
                return Ok(Some(v));
            };
            let near = tree.overlapping_in(&q, deviation, &mut space);
            charge(budget, near.len().max(1))?;
            let on = near.iter().any(|&i| {
                segments
                    .get(i)
                    .is_some_and(|s| segment_distance(s, p) <= deviation)
            });
            if !on {
                return Ok(Some(v));
            }
        }
    }
    Ok(None)
}

/// A loop's place in the nesting: how many loops lie round it, and the deepest of them.
struct Depth {
    depth: usize,
    parent: Option<usize>,
}

/// Each raw loop's depth and parent, by a ray from its first vertex towards `+x` across
/// the other loops' segments, the candidates from the box tree; or the vertex lying on
/// another loop.
fn nesting(
    raw: &[Vec<VertexId>],
    points: &[Vec<Point2>],
    budget: &mut Budget,
) -> Result<Result<Vec<Depth>, VertexId>, MeshError> {
    // Every segment, with its loop.
    let mut owner = Vec::new();
    let mut ends = Vec::new();
    let mut boxes = Vec::new();
    let mut right = f64::NEG_INFINITY;
    for (l, p) in points.iter().enumerate() {
        for (i, &a) in p.iter().enumerate() {
            let b = p.get(i + 1).or_else(|| p.first()).copied().unwrap_or(a);
            let Some(e) = Extent2d::spanning(a, b) else {
                continue;
            };
            right = right.max(e.x_max());
            owner.push(l);
            ends.push((a, b));
            boxes.push(e);
        }
    }
    let tree = BoxTree::new(&boxes);
    let mut space = Overlaps::new();
    let mut inside: Vec<Vec<usize>> = Vec::with_capacity(points.len());
    for (l, p) in points.iter().enumerate() {
        let (Some(&o), Some(&v)) = (p.first(), raw.get(l).and_then(|r| r.first())) else {
            inside.push(Vec::new());
            continue;
        };
        let Some(ray) = Extent2d::from_bounds(o.x, o.y, right.max(o.x), o.y) else {
            return Ok(Err(v));
        };
        let near = tree.overlapping_in(&ray, 0.0, &mut space);
        charge(budget, near.len().max(1))?;
        let mut odd: BTreeMap<usize, bool> = BTreeMap::new();
        for &i in near {
            let (Some(&m), Some(&(a, b))) = (owner.get(i), ends.get(i)) else {
                continue;
            };
            if m == l || (a.y <= o.y) == (b.y <= o.y) {
                continue;
            }
            let side = orient2d(a, b, o);
            let crosses = match side {
                Ordering::Equal => return Ok(Err(v)),
                // Upwards, the ray crosses when the vertex is left of the segment.
                Ordering::Greater => a.y <= o.y,
                Ordering::Less => b.y <= o.y,
            };
            if crosses {
                let e = odd.entry(m).or_insert(false);
                *e = !*e;
            }
        }
        inside.push(
            odd.into_iter()
                .filter(|&(_, o)| o)
                .map(|(m, _)| m)
                .collect(),
        );
    }
    let depths: Vec<usize> = inside.iter().map(Vec::len).collect();
    Ok(Ok(inside
        .iter()
        .map(|round| Depth {
            depth: round.len(),
            parent: round
                .iter()
                .copied()
                .max_by_key(|&m| depths.get(m).copied().unwrap_or(0)),
        })
        .collect()))
}

/// A loop of points fitted within `deviation`: a whole circle, else its collinear runs
/// removed and its circular runs replaced by arcs, the rest as lines (the pin's
/// `fit_loop`). `eps` is the resolution: points within it of a line or circle are on it.
pub(crate) fn fit_loop(
    points: &[Point2],
    deviation: f64,
    eps: f64,
    budget: &mut Budget,
) -> Result<Vec<Segment>, MeshError> {
    charge(budget, points.len())?;
    if let Some(c) = whole_circle(points, deviation, eps) {
        return Ok(vec![c]);
    }
    let points = straight_corners(points, eps, budget)?;
    partial_arcs(&points, deviation, eps, budget)
}

/// The algebraic (Kåsa) circle through `points` by least squares: its centre, or `None`
/// for points along a line.
fn kasa(points: &[Point2]) -> Option<Point2> {
    let n = points.len() as f64;
    let (sx, sy) = points
        .iter()
        .fold((0.0, 0.0), |(x, y), p| (x + p.x, y + p.y));
    let mean = Point2::new(sx / n, sy / n);
    let (mut xx, mut xy, mut yy, mut xq, mut yq) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for p in points {
        let d = *p - mean;
        let q = d.dot(d);
        xx += d.x * d.x;
        xy += d.x * d.y;
        yy += d.y * d.y;
        xq += d.x * q;
        yq += d.y * q;
    }
    let det = xx * yy - xy * xy;
    // Below rounding of the moments, the points are along a line.
    let floor = (xx + yy) * (xx + yy) * f64::EPSILON;
    if det <= floor {
        return None;
    }
    let c = mean + Vec2::new(yy * xq - xy * yq, xx * yq - xy * xq) * (0.5 / det);
    (c.x.is_finite() && c.y.is_finite()).then_some(c)
}

/// The signed angle from `a` to `b` about `c`.
fn step(c: Point2, a: Point2, b: Point2) -> f64 {
    let (u, v) = (a - c, b - c);
    atan2(cross(u, v), u.dot(v))
}

/// The sagitta of a chord subtending `angle` on a circle of `radius`.
fn sagitta(radius: f64, angle: f64) -> f64 {
    radius * (1.0 - cos(angle.abs() * 0.5))
}

/// Steps from `points[i]` to `points[i + 1]` (and round to the first when `closed`), all
/// one way, each at most [`MAX_STEP`] with its chord's sagitta plus `residual` within
/// `deviation`: their sum, or `None`.
fn sweep(
    points: &[Point2],
    closed: bool,
    c: Point2,
    radius: f64,
    residual: f64,
    deviation: f64,
) -> Option<f64> {
    let wrap = points.first().filter(|_| closed);
    let mut total = 0.0;
    let mut sign = 0.0;
    for (a, b) in points.iter().zip(points.iter().skip(1).chain(wrap)) {
        let s = step(c, *a, *b);
        if sign == 0.0 {
            sign = s.signum();
        }
        if !(s * sign > 0.0
            && s.abs() <= MAX_STEP + STEP_SLACK
            && sagitta(radius, s) + residual <= deviation)
        {
            return None;
        }
        total += s;
    }
    Some(total)
}

/// The whole circle the loop samples, when every point lies on it and every chord is
/// within the deviation.
fn whole_circle(points: &[Point2], deviation: f64, eps: f64) -> Option<Segment> {
    if points.len() < 3 {
        return None;
    }
    let c = kasa(points)?;
    let n = points.len() as f64;
    let radius = points.iter().map(|p| p.distance(c)).sum::<f64>() / n;
    let residual = points
        .iter()
        .map(|p| (p.distance(c) - radius).abs())
        .fold(0.0, f64::max);
    if !(radius > eps && residual <= ON_CIRCLE * eps) {
        return None;
    }
    let total = sweep(points, true, c, radius, residual, deviation)?;
    // Once round: the steps' sum is the winding number's TAU, up to rounding.
    if (total.abs() - TAU).abs() > PI {
        return None;
    }
    let sense = if total > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Some(Segment::circle(c, radius, sense))
}

/// The loop with the points of each straight run removed: a point goes when it, and every
/// point already dropped on either side of it, lies within `eps` of the chord its two kept
/// neighbours would leave, so every input point stays within `eps` of the output polyline
/// (and so does every input side, the distance to a chord being convex). One pass and the
/// seam. Each run's dropped points are kept as their convex hull (exact, by `orient2d`):
/// the farthest of them from a chord is a hull corner, and a straight run's hull is its two
/// ends, so a removal checks a handful of points, not the run. The pin's `straight_corners`
/// (followed here until PF2449) bounds each removal by `eps / n` against its current
/// neighbours only, so the total is `eps` but a long run of rounded points (a rounded mesh's
/// rings, 1e-7 off a line, a thousand of them) keeps every point.
fn straight_corners(
    points: &[Point2],
    eps: f64,
    budget: &mut Budget,
) -> Result<Vec<Point2>, MeshError> {
    // `gone[i]`: the hull of the points dropped between `out[i - 1]` and `out[i]` (round
    // the loop for 0).
    let mut out: Vec<Point2> = Vec::with_capacity(points.len());
    let mut gone: Vec<Vec<Point2>> = Vec::with_capacity(points.len());
    for &p in points {
        charge(budget, 1)?;
        out.push(p);
        gone.push(Vec::new());
        while out.len() >= 3 {
            let k = out.len();
            let (Some(&a), Some(&b), Some(&c)) = (out.get(k - 3), out.get(k - 2), out.get(k - 1))
            else {
                break;
            };
            let (Some(before), Some(after)) = (gone.get(k - 2), gone.get(k - 1)) else {
                break;
            };
            if !within(a, c, &[before, after], b, eps, budget)? {
                break;
            }
            let run = hull_of(&[
                &gone.remove(k - 2),
                &[b],
                gone.last().map_or(&[][..], |g| g),
            ]);
            out.remove(k - 2);
            if let Some(last) = gone.last_mut() {
                *last = run;
            }
        }
    }
    // The seam: the last point between its neighbour and the first, then the first
    // between the last and the second.
    loop {
        let k = out.len();
        if k <= 3 {
            break;
        }
        let (Some(&y), Some(&z), Some(&a), Some(&b)) =
            (out.get(k - 2), out.get(k - 1), out.first(), out.get(1))
        else {
            break;
        };
        let (Some(gz), Some(ga), Some(gb)) = (gone.get(k - 1), gone.first(), gone.get(1)) else {
            break;
        };
        if within(y, a, &[gz, ga], z, eps, budget)? {
            out.pop();
            let gz = gone.pop().unwrap_or_default();
            if let Some(first) = gone.first_mut() {
                *first = hull_of(&[&gz, &[z], first]);
            }
        } else if within(z, b, &[ga, gb], a, eps, budget)? {
            out.remove(0);
            let ga = gone.remove(0);
            if let Some(next) = gone.first_mut() {
                *next = hull_of(&[&ga, &[a], next]);
            }
        } else {
            break;
        }
    }
    Ok(out)
}

/// Whether `b` and every point of `run` lie within `eps` of the chord from `a` to `c`
/// ([`straight_corners`]), stopping at the first that does not; a unit charged for each
/// point checked past the first four (a straight run's two ends on either side), which the
/// point's own unit covers.
fn within(
    a: Point2,
    c: Point2,
    run: &[&[Point2]],
    b: Point2,
    eps: f64,
    budget: &mut Budget,
) -> Result<bool, MeshError> {
    let chord = Segment::line(a, c);
    if segment_distance(&chord, b) > eps {
        return Ok(false);
    }
    let mut checked = 0;
    for &q in run.iter().flat_map(|r| r.iter()) {
        checked += 1;
        if checked > 4 {
            charge(budget, 1)?;
        }
        if segment_distance(&chord, q) > eps {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The corners of the convex hull of `parts`' points (Andrew's monotone chain, exact turns
/// by `orient2d`, points on a side dropped): a straight run's hull is its two ends.
fn hull_of(parts: &[&[Point2]]) -> Vec<Point2> {
    let mut points: Vec<Point2> = parts.iter().flat_map(|p| p.iter().copied()).collect();
    points.sort_by(|p, q| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
    points.dedup();
    if points.len() <= 2 {
        return points;
    }
    let chain = |points: &mut dyn Iterator<Item = Point2>| {
        let mut h: Vec<Point2> = Vec::new();
        for p in points {
            while let [.., o, a] = h[..] {
                if orient2d(o, a, p) == Ordering::Greater {
                    break;
                }
                h.pop();
            }
            h.push(p);
        }
        h.pop();
        h
    };
    let mut lower = chain(&mut points.iter().copied());
    let upper = chain(&mut points.iter().rev().copied());
    lower.extend(upper);
    lower
}

/// The arc through a run's first and last points, its centre on their bisector, when
/// every point lies on it and every chord is within the deviation (the pin's
/// `partial_arc`).
fn partial_arc(run: &[Point2], deviation: f64, eps: f64) -> Option<Segment> {
    if run.len() < MIN_ARC_POINTS {
        return None;
    }
    let (first, last) = (*run.first()?, *run.last()?);
    let chord = last - first;
    let length = chord.length();
    if length <= ON_CIRCLE * eps {
        return None;
    }
    let seed = kasa(run)?;
    let normal = Vec2::new(-chord.y, chord.x) * (1.0 / length);
    let middle = first.midpoint(last);
    let c = middle + normal * (seed - middle).dot(normal);
    let radius = c.distance(first);
    if !(radius.is_finite() && radius > eps) {
        return None;
    }
    let residual = run
        .iter()
        .map(|p| (p.distance(c) - radius).abs())
        .fold(0.0, f64::max);
    if residual > ON_CIRCLE * eps {
        return None;
    }
    let total = sweep(run, false, c, radius, residual, deviation)?;
    // An arc within the resolution of its chord is a line; one past a turn is not an arc.
    if !(sagitta(radius, total) > ON_CIRCLE * eps && total.abs() < TAU) {
        return None;
    }
    let sense = if total > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Some(Segment::arc(c, first, last, sense))
}

/// The loop from its sharpest corner, closed (its first point again at the end), so a
/// circular run is not cut at the seam.
fn ring_at_sharpest(points: &[Point2]) -> Vec<Point2> {
    let n = points.len();
    let turn = |i: usize| -> f64 {
        let (Some(&a), Some(&b), Some(&c)) = (
            points.get((i + n - 1) % n),
            points.get(i),
            points.get((i + 1) % n),
        ) else {
            return 0.0;
        };
        let (u, v) = (b - a, c - b);
        atan2(cross(u, v), u.dot(v)).abs()
    };
    let mut best = (0, f64::NEG_INFINITY);
    for i in 0..n {
        let t = turn(i);
        if t > best.1 {
            best = (i, t);
        }
    }
    points
        .iter()
        .cycle()
        .skip(best.0)
        .take(n + 1)
        .copied()
        .collect()
}

/// Circular runs as arcs, the rest as lines: from the sharpest corner, each arc the
/// longest run found by doubling its length until a run fails, then halving between the
/// last that fitted and the first that did not (O(n log n) fits in all, where the pin
/// regrows every run a point at a time, O(n²), to a 4M cap that gives up to a polygon).
fn partial_arcs(
    points: &[Point2],
    deviation: f64,
    eps: f64,
    budget: &mut Budget,
) -> Result<Vec<Segment>, MeshError> {
    let n = points.len();
    let ring = if n < MIN_ARC_POINTS {
        points.iter().chain(points.first()).copied().collect()
    } else {
        ring_at_sharpest(points)
    };
    let mut segs = Vec::new();
    let mut at = 0;
    while at < n {
        if let Some((end, arc)) = longest_arc(&ring, at, n, deviation, eps, budget)? {
            segs.push(arc);
            at = end;
        } else {
            let (Some(&a), Some(&b)) = (ring.get(at), ring.get(at + 1)) else {
                break;
            };
            segs.push(Segment::line(a, b));
            at += 1;
        }
    }
    Ok(segs)
}

/// The longest arc from `ring[at]` ending by `ring[n]`: at least [`MIN_ARC_POINTS`]
/// points, its length doubled while it fits, then halved between the last that fitted and
/// the first that did not. A longer run that fits past a shorter one that does not is not
/// sought (the pin's growth stops at the first failure too).
fn longest_arc(
    ring: &[Point2],
    at: usize,
    n: usize,
    deviation: f64,
    eps: f64,
    budget: &mut Budget,
) -> Result<Option<(usize, Segment)>, MeshError> {
    let mut fits = |end: usize| -> Result<_, MeshError> {
        let Some(run) = ring.get(at..=end) else {
            return Ok(None);
        };
        charge(budget, run.len())?;
        Ok(partial_arc(run, deviation, eps))
    };
    let least = at + MIN_ARC_POINTS - 1;
    if least > n {
        return Ok(None);
    }
    let Some(arc) = fits(least)? else {
        return Ok(None);
    };
    let mut best = (least, arc);
    let mut len = MIN_ARC_POINTS - 1;
    let mut bad = None;
    while bad.is_none() && best.0 < n {
        len *= 2;
        let end = (at + len).min(n);
        match fits(end)? {
            Some(arc) => best = (end, arc),
            None => bad = Some(end),
        }
    }
    if let Some(mut hi) = bad {
        while hi - best.0 > 1 {
            let mid = best.0 + (hi - best.0) / 2;
            match fits(mid)? {
                Some(arc) => best = (mid, arc),
                None => hi = mid,
            }
        }
    }
    Ok(Some(best))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;
    use scx_num::fmath::sin;

    fn circular(c: Point2, r: f64, n: usize, phase: f64) -> Vec<Point2> {
        (0..n)
            .map(|i| {
                let a = (i as f64 + phase) * TAU / n as f64;
                Point2::new(c.x + r * cos(a), c.y + r * sin(a))
            })
            .collect()
    }

    fn fit(points: &[Point2], deviation: f64) -> Vec<Segment> {
        fit_loop(points, deviation, 1e-6, &mut Budget::unlimited()).unwrap()
    }

    fn assert_circle(s: &[Segment], c: Point2, r: f64) {
        let [Segment::Circle { centre, radius, .. }] = s else {
            panic!("not one circle: {s:?}");
        };
        assert!(
            centre.distance(c) < 1e-9 && (radius - r).abs() < 1e-9,
            "{s:?}"
        );
    }

    /// `MR/tests.rs:247`: a coarse polygon is not rounded, a fine one within the fit is a
    /// circle, and one whose chords exceed the fit stays a polygon.
    #[test]
    fn coarse_polygons_are_not_rounded() {
        let o = Point2::new(0.0, 0.0);
        assert_eq!(fit(&circular(o, 10.0, 6, 0.0), 1.0).len(), 6);
        let sixteen = circular(o, 10.0, 16, 0.0);
        assert_eq!(fit(&sixteen, 0.001).len(), 16);
        assert_circle(&fit(&sixteen, 0.2), o, 10.0);
        // The 16-gon's sagitta, 10(1 - cos(π/16)) = 0.19215, decides: just below it, lines.
        assert_eq!(fit(&sixteen, 0.192).len(), 16);
    }

    /// `MR/tests.rs:328`: the 12-gon a little outside the square's corners fits a circle
    /// of its own radius (that the circle then crosses the square is the region's to
    /// find; `tests/extrusion.rs` checks it).
    #[test]
    fn a_twelve_gon_fits_its_circle() {
        let points = circular(Point2::new(0.0, 0.0), 1.02, 12, 0.5);
        assert_circle(&fit(&points, 0.05), Point2::new(0.0, 0.0), 1.02);
    }

    /// The pin's notch (`MR/tests.rs:374`): a half circle between straight sides becomes
    /// one arc, its ends the profile's own points.
    #[test]
    fn a_partial_circle_becomes_one_arc() {
        let mut points = vec![
            Point2::new(0.0, 0.0),
            Point2::new(20.0, 0.0),
            Point2::new(20.0, 12.0),
        ];
        points.extend((0..=48).map(|i| {
            let a = -f64::from(i) * PI / 48.0;
            Point2::new(10.0 + 4.0 * cos(a), 12.0 + 4.0 * sin(a))
        }));
        points.push(Point2::new(0.0, 12.0));
        let s = fit(&points, 0.05);
        let arcs: Vec<_> = s
            .iter()
            .filter(|s| matches!(s, Segment::Arc { .. }))
            .collect();
        assert_eq!(arcs.len(), 1, "{s:?}");
        let Segment::Arc {
            centre, start, end, ..
        } = *arcs[0]
        else {
            unreachable!()
        };
        assert!(centre.distance(Point2::new(10.0, 12.0)) < 1e-9);
        assert_eq!((start, end), (points[3], points[51]));
        // Three lines and the arc's two neighbours: the sides at x = 20 and x = 0 and the
        // bottom, and the arc.
        assert_eq!(s.len(), 6, "{s:?}");
    }

    /// Collinear subdivisions go; the corners stay; every point stays within `eps`.
    #[test]
    fn straight_corners_keep_the_corners() {
        let mut points = Vec::new();
        for (a, b) in [
            ((0.0, 0.0), (4.0, 0.0)),
            ((4.0, 0.0), (4.0, 3.0)),
            ((4.0, 3.0), (0.0, 0.0)),
        ] {
            for i in 0..7 {
                let t = f64::from(i) / 7.0;
                points.push(Point2::new(a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
            }
        }
        // Start mid-side, so the seam lies in a straight run.
        points.rotate_left(3);
        let kept = straight_corners(&points, 1e-6, &mut Budget::unlimited()).unwrap();
        assert_eq!(kept.len(), 3, "{kept:?}");
    }

    /// PF2449: a long side of points each a rounding (`1e-7`) off the line, as a rounded
    /// mesh's rings give, is one side at `eps = 1e-6`, where `eps / n` kept every point;
    /// a bow of `2e-6` across the same side stays, its middle point more than `eps` off
    /// the chord though each step bends it far less.
    #[test]
    fn a_rounded_side_is_one_side_and_a_bow_is_not() {
        let n = 1000;
        let side = |bow: f64| -> Vec<Point2> {
            let mut points: Vec<Point2> = (0..=n)
                .map(|i| {
                    let t = f64::from(i) / f64::from(n);
                    let wobble = if i % 2 == 0 { 1e-7 } else { -1e-7 };
                    let y = 4.0 * bow * t * (1.0 - t) + if i == 0 || i == n { 0.0 } else { wobble };
                    Point2::new(10.0 * t, y)
                })
                .collect();
            points.extend([Point2::new(10.0, 5.0), Point2::new(0.0, 5.0)]);
            points
        };
        let kept = straight_corners(&side(0.0), 1e-6, &mut Budget::unlimited()).unwrap();
        assert_eq!(kept.len(), 4, "{}", kept.len());
        let bowed = side(2e-6);
        let kept = straight_corners(&bowed, 1e-6, &mut Budget::unlimited()).unwrap();
        assert!(kept.len() > 4, "{}", kept.len());
        let polyline: Vec<Segment> = (0..kept.len())
            .map(|i| Segment::line(kept[i], kept[(i + 1) % kept.len()]))
            .collect();
        for &p in &bowed {
            let d = polyline
                .iter()
                .map(|s| segment_distance(s, p))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= 1e-6, "{p:?} {d}");
        }
    }
}
