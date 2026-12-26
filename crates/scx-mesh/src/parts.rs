// Written for solidcorex. Apache-2.0.
//! Shoulder parts (research 78 ME5, R13, R14, R6): a closed mesh cut at its planar
//! shoulders into pieces that are each an extrusion (ME4), the pieces joined by the n-ary
//! union (BO11), and the whole accepted by the two-sided distance proof (ME11).
//!
//! - **Shoulders.** Triangles are grouped by their normal's axis (the normal flipped into
//!   one hemisphere and keyed to [`AXIS_KEY`], as ME4 does). Along a group's axis a
//!   triangle is flat when its corners' heights lie within the resolution of each other;
//!   flat triangles are clustered by height, each cluster no wider than the resolution. A
//!   group with two clusters or more (a step and the end it steps towards) is measured
//!   along its axis, and each cluster strictly inside the mesh's extent along it (by more
//!   than the resolution at both ends) is a shoulder, weighed by its area. Groups with one
//!   cluster (a cylinder's wall strips) are not measured, so finding the shoulders costs a
//!   sort and one pass over the vertices per stepped axis, not one per normal.
//! - **The cut** at a shoulder's plane: each vertex within the resolution of the plane is
//!   projected onto it; each edge from one side to the other is cut once, as a function of
//!   the edge (its lower vertex first), so the two triangles sharing it share the point; a
//!   triangle lying in the plane goes to the half it faces out of. The section (the edges
//!   the two halves share) is capped by [`scx_tess::cdt::triangulate`], with no point
//!   added: one triangulation in the plane's frame, counter-clockwise about the normal for
//!   the lower half and turned over for the upper. Each half is split into its connected
//!   pieces, each checked closed and manifold as a [`TriMesh`].
//! - **Recursion with fixed limits** (01 §5.2): every piece is first tried as an
//!   extrusion ([`crate::extrusion`]); one that is not is cut again, to [`MAX_DEPTH`] levels,
//!   and at most [`MAX_ATTEMPTS`] cuts are tried over the whole search. Shoulders are tried
//!   largest area first; the first cut whose every piece is an extrusion is kept. The
//!   whole mesh is not tried as an extrusion: R14's order tries it first.
//! - **Wall facets are not shoulders** (PF1830). A piece whose section has an arc ending on
//!   one of the cuts that bound it, the arc's circle passing that cut by no more than the
//!   fit's deviation, was cut at a chord facet of its own curved wall, which a tessellation
//!   within the deviation lays flat wherever its chords fall symmetric about the wall's
//!   extreme. The union would fill the circle's segment under the chord, unseen by the proof
//!   (the mesh holds it too), so the piece is not taken and that cut fails
//!   ([`NotParts::WallFacet`]); the rule's only measure is the fit's deviation.
//! - **A cut is not a wall** (PF4610, an scx rule with no pin counterpart). A piece
//!   lying in a cut that bounds it, the cut slanted to the piece's axis (neither its cap
//!   nor along it), is not taken ([`NotParts::SlantedCut`]): the extrusion predicate would
//!   read the slanted face as a wall thinner than the deviation and drop the sliver between
//!   it and the cap, though the cut made that face exactly. The pin reaches the faceted
//!   body on such meshes only because its union of hinted pieces is invalid.
//! - **The union** of the pieces' prisms by [`scx_boolean::boolean_all`], then
//!   [`prove_fit`] of the union against the whole mesh: the one proof, and the result's.
//!   The pieces are found by ME4's predicate and fit alone, with no proof each (research
//!   78 ME6): the union's proof covers every point of every piece that is not inside
//!   another, so a piece's own proof adds nothing to what is returned. Should the union
//!   exceed the fit, the search is run once more with each piece proven against its own
//!   piece of the mesh, so a piece that exceeds is passed over for the next cut, as when
//!   every piece was proven; [`Proof::Exceeds`] of that union is not this form.
//! - **"Not this form" is typed** ([`NotParts`], R14); any error stops the operation.
//!   [`MAX_TRIANGLES`] is a refusal, since it bounds the recursion; the pin's caps that give
//!   up quietly (32 components, 256 faces, 16 axes, 8 cuts a level) are not ported: the
//!   work is charged to the operation's budget.
//!
//! Units of work charged: one per triangle grouped and per vertex measured for the
//! shoulders, one per triangle cut and per section edge, the triangulation's own, and
//! those of the extrusions, the union and the proofs.

use scx_brep::{Brep, Changes};
use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean_all};
use scx_brep::op::{Cx, Done, Outcome, Warning};
use scx_make::{Made, PrismFaces, Span};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_tess::cdt::{CdtError, triangulate};

use crate::distance::{Fit, Proof, prove_fit};
use crate::error::{MeshDefect, MeshError, MeshRefusal};
use crate::extrusion::{
    AXIS_KEY, NotExtrusion, Recognised, Swept, extrusion_proven, extrusion_unproven, hint,
};
use crate::mesh::{TriMesh, VertexId};

/// The deepest a piece is cut: a piece made by this many cuts is not cut again (the pin's
/// eight levels, `MR/parts.rs:16`).
pub const MAX_DEPTH: usize = 8;

/// The most cuts tried over one search, those whose pieces failed included (the pin's 24,
/// `MR/parts.rs:15`).
pub const MAX_ATTEMPTS: usize = 24;

/// The most triangles a mesh may have for [`parts`]: the bound on the recursion's size
/// (the pin's `MAX_TRIANGLES`, `MR/mod.rs:73`; research 78 §3.6 keeps it a refusal).
pub const MAX_TRIANGLES: usize = 50_000;

/// A plane a mesh was cut at: the points `p` with `p · normal = height`, `p` from the
/// world origin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cut {
    /// The plane's unit normal: the lower half lies on its negative side.
    pub normal: Vec3,
    /// The plane's height along the normal.
    pub height: Length,
}

/// A piece of shoulder parts: the prism recognised from its piece of the mesh (ME4's
/// predicate and fit), accepted with the others by the union's proof.
#[derive(Debug, Clone)]
pub struct Piece {
    /// The prism and its faces by region (face ids of this prism, not of the union).
    pub made: Made<PrismFaces>,
    /// The profile's plane: the regions lie in its `x, y` plane, the prism along its z.
    pub frame: Frame,
    /// The cap heights along the frame's z axis.
    pub span: Span,
}

impl From<Swept> for Piece {
    fn from(s: Swept) -> Self {
        Self {
            made: s.made,
            frame: s.frame,
            span: s.span,
        }
    }
}

/// A mesh recognised as shoulder parts.
#[derive(Debug, Clone)]
pub struct Parted {
    /// The union of the pieces' prisms.
    pub body: Brep,
    /// Each piece as recognised, in the order cut: the lower half's pieces before the
    /// upper's.
    pub pieces: Vec<Piece>,
    /// The planes cut at, each before the cuts of its halves.
    pub cuts: Vec<Cut>,
    /// The two-sided proof of [`Parted::body`] against the whole mesh:
    /// [`Proof::Proven`] within the fit, or [`Proof::Unproven`], stating no deviation.
    pub proof: Proof,
    /// What the union of the pieces said: each gap or crevice under the resolution it closed
    /// ([`WarningKind::FeatureRemoved`](scx_brep::op::WarningKind)), on the entities its
    /// steps name (row `PF4223`).
    pub warnings: Vec<Warning>,
}

impl Outcome for Parted {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    /// What the union of the pieces said ([`Parted::warnings`]) and the body's own Sampled
    /// and Decided records ([`marked`](scx_brep::op::marked)), read when asked.
    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Owned(scx_brep::op::marked(self.warnings.clone(), &self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// Why a mesh is not shoulder parts: the first reason met in the search's order (R14).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotParts {
    /// No planar shoulder lies strictly inside the mesh along any axis.
    NoShoulder,
    /// A piece is not an extrusion, and is not cut further.
    Piece {
        /// Why not (for its axis of largest area).
        why: NotExtrusion,
    },
    /// A section could not be capped: the triangulation refused its edges (two at one
    /// place in the plane, or crossing).
    Cap(CdtError),
    /// A half, once capped, is not a closed manifold mesh (two loops of the section touch
    /// at a vertex, or a piece pinches).
    Half(MeshRefusal),
    /// A piece is still not an extrusion after [`MAX_DEPTH`] cuts.
    Depth,
    /// [`MAX_ATTEMPTS`] cuts were tried.
    Attempts,
    /// A cut lies on a facet of a curved wall, not on a shoulder: an arc of a piece's
    /// section ends on the cut and its circle passes the cut by no more than the fit's
    /// deviation: a chord facet of that wall the mesh lays flat in the cut's plane.
    WallFacet {
        /// The cut.
        cut: Cut,
    },
    /// A piece lies in one of the cuts that bound it, the cut neither square to the piece's
    /// axis (a cap) nor along it (a wall): the piece is not a prism along that axis, however
    /// thin the slant, since a cut is exact.
    SlantedCut {
        /// The cut.
        cut: Cut,
    },
    /// The union lies farther than the fit from the mesh (ME11).
    Exceeds {
        /// A certified lower bound above the deviation.
        at_least: Length,
    },
}

/// The mesh as pieces cut at its planar shoulders, each an extrusion, joined by a union
/// and accepted by the two-sided proof (research 78 ME5).
///
/// One budget from `cx` ([`Cx::budget`]) is charged for the whole search: the shoulders,
/// the cuts, the caps, every piece's extrusion, the union and its proof (and, when that
/// union exceeds the fit, the search again with each piece proven).
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`] for a deviation below the resolution or not
///   finite; [`MeshRefusal::OpenEdge`] for a mesh that is not closed;
///   [`MeshRefusal::TooManyTriangles`] for more than [`MAX_TRIANGLES`].
/// - [`MeshError::Exhausted`] when the budget runs out before the form is decided, and
///   [`MeshError::Stopped`] for a stop.
/// - [`MeshError::Boolean`] for a union [`boolean_all`] does not finish; those of
///   [`crate::extrusion`] and [`prove_fit`].
pub fn parts(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
) -> Result<Recognised<Parted, NotParts>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    let triangles = mesh.triangles().len();
    if triangles > MAX_TRIANGLES {
        return Err(MeshError::Refused(MeshRefusal::TooManyTriangles {
            triangles,
        }));
    }
    let mut budget = cx.budget();
    parts_on(mesh, fit, cx, &mut budget)
}

/// [`parts`] of a closed mesh within [`MAX_TRIANGLES`] and a checked fit, charged to
/// `budget` ([`crate::reconstruct`] shares one budget over every form).
pub(crate) fn parts_on(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Parted, NotParts>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut exceeds = None;
    for each in [Pieces::Unproven, Pieces::Proven] {
        let mut search = Search {
            fit,
            zone,
            pieces: each,
            budget,
            attempts: 0,
            first: None,
        };
        let Some((pieces, cuts)) = search.split(mesh, 0, &[], cx)? else {
            let why = search.first.unwrap_or(NotParts::NoShoulder);
            return Ok(Recognised::NotRecognised { why });
        };
        let bodies: Vec<&Brep> = pieces.iter().map(|e| &e.made.body).collect();
        let (body, warnings) = combined(&bodies, BooleanOp::Union, cx, budget)?;
        let proof = prove_fit(mesh, &body, fit, cx.doc, budget, cx.stop)?;
        if let Proof::Exceeds { at_least } = proof {
            exceeds = Some(at_least);
            continue;
        }
        return Ok(Recognised::Found(Parted {
            body,
            pieces,
            cuts,
            proof,
            warnings,
        }));
    }
    let at_least = exceeds.unwrap_or(fit.deviation);
    Ok(Recognised::NotRecognised {
        why: NotParts::Exceeds { at_least },
    })
}

/// Whether each piece is proven against its own piece of the mesh while searching.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Pieces {
    /// By ME4's predicate and fit alone; the union's proof accepts them.
    Unproven,
    /// Each by ME11's proof too, so a piece that exceeds the fit is passed over.
    Proven,
}

/// The search's state: the fit, the resolution, how pieces are accepted, the one budget,
/// the cuts tried and the first reason met.
struct Search<'b> {
    fit: Fit,
    zone: f64,
    pieces: Pieces,
    budget: &'b mut Budget,
    attempts: usize,
    first: Option<NotParts>,
}

/// A piece's recognised pieces and the cuts that made them.
type Split = (Vec<Piece>, Vec<Cut>);

impl Search<'_> {
    fn note(&mut self, why: NotParts) {
        self.first.get_or_insert(why);
    }

    /// `mesh`, made by `depth` cuts (`bounds`, each with the side `mesh` lies on), as
    /// extrusions: itself when `depth > 0` and it is one, else cut at its shoulders. `None`
    /// when no cut within the limits gives extrusions.
    ///
    /// A piece whose section has an arc ending on one of its bounding cuts, the arc's circle
    /// passing that cut by no more than the fit's deviation, was cut at a facet of its own
    /// curved wall: a chord of that circle the mesh lays flat in the cut's plane (a
    /// tessellation within the deviation puts one wherever its chords fall symmetric about
    /// the wall's extreme). The union would fill the circle's segment under that chord, which
    /// the proof cannot see (the mesh holds it too), so the piece is not taken and the cut
    /// fails ([`NotParts::WallFacet`]). A real shoulder crossed by a bore that passes it by
    /// no more than the deviation reads the same: at that fit the two are not told apart, and
    /// the one wall is the reading taken.
    fn split(
        &mut self,
        mesh: &TriMesh,
        depth: usize,
        bounds: &[Bound],
        cx: &mut Cx<'_>,
    ) -> Result<Option<Split>, MeshError> {
        poll(cx.stop)?;
        if depth > 0 {
            let found = match self.pieces {
                Pieces::Unproven => match extrusion_unproven(mesh, self.fit, cx, self.budget)? {
                    Recognised::Found(s) => Ok(s),
                    Recognised::NotRecognised { why } => Err(why),
                },
                Pieces::Proven => match extrusion_proven(mesh, self.fit, cx, self.budget)? {
                    Recognised::Found((s, _)) => Ok(s),
                    Recognised::NotRecognised { why } => Err(why),
                },
            };
            match found {
                Ok(swept) => {
                    let deviation = self.fit.deviation.mm();
                    if let Some(cut) = wall_facet(&swept, bounds, self.zone, deviation) {
                        self.note(NotParts::WallFacet { cut });
                        return Ok(None);
                    }
                    charge(self.budget, mesh.triangles().len() * bounds.len())?;
                    if let Some(cut) = slanted_cut(mesh, &swept, bounds, self.zone.max(swept.zone))
                    {
                        self.note(NotParts::SlantedCut { cut });
                        return Ok(None);
                    }
                    return Ok(Some((vec![Piece::from(swept)], Vec::new())));
                }
                Err(why) => self.note(NotParts::Piece { why }),
            }
        }
        if depth >= MAX_DEPTH {
            self.note(NotParts::Depth);
            return Ok(None);
        }
        let candidates = shoulders(mesh, self.zone, self.budget, cx.stop)?;
        if candidates.is_empty() {
            self.note(NotParts::NoShoulder);
            return Ok(None);
        }
        'cuts: for cut in candidates {
            if self.attempts >= MAX_ATTEMPTS {
                self.note(NotParts::Attempts);
                return Ok(None);
            }
            self.attempts += 1;
            let halves = match halve(mesh, &cut, self.zone, self.budget, cx.stop)? {
                Ok(h) => h,
                Err(why) => {
                    self.note(why);
                    continue;
                }
            };
            let mut found = Vec::new();
            let mut cuts = vec![Cut {
                normal: cut.normal,
                height: Length::from_mm(cut.height),
            }];
            for (piece, above) in &halves {
                let mut within = bounds.to_vec();
                within.push(Bound {
                    normal: cut.normal,
                    height: cut.height,
                    above: *above,
                });
                match self.split(piece, depth + 1, &within, cx)? {
                    Some((e, c)) => {
                        found.extend(e);
                        cuts.extend(c);
                    }
                    None => continue 'cuts,
                }
            }
            return Ok(Some((found, cuts)));
        }
        Ok(None)
    }
}

fn charge(budget: &mut Budget, work: usize) -> Result<(), MeshError> {
    budget.charge(work as u64).map_err(MeshError::Exhausted)
}

fn poll(stop: &Stop) -> Result<(), MeshError> {
    stop.check().map_err(|_| MeshError::Stopped)
}

fn point(mesh: &TriMesh, v: VertexId) -> Point3 {
    mesh.positions()
        .get(v.index())
        .copied()
        .unwrap_or(Point3::ORIGIN)
}

/// A candidate cut: a plane and the area of the mesh's triangles lying in it.
struct Shoulder {
    normal: Vec3,
    height: f64,
    area: f64,
}

/// A cut bounding a piece: its plane and the side the piece lies on.
#[derive(Clone, Copy)]
struct Bound {
    normal: Vec3,
    height: f64,
    /// The piece lies on the plane's positive side.
    above: bool,
}

/// The first of `bounds` at a facet of `swept`'s curved wall (see [`Search::split`]): a cut
/// along the prism's axis (its normal off square to the axis by no more than `zone` over the
/// prism's length) where an arc of the section ends, within `zone`, and the arc's circle
/// passes to the cut's far side by no more than `deviation`.
fn wall_facet(swept: &Swept, bounds: &[Bound], zone: f64, deviation: f64) -> Option<Cut> {
    let f = &swept.frame;
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let length = (swept.span.end.mm() - swept.span.start.mm()).abs();
    let o = f.origin().to_vec();
    bounds.iter().find_map(|b| {
        if b.normal.dot(z).abs() * length > zone {
            return None;
        }
        // The cut's trace in the section: m . p = level, m a unit vector.
        let m = Vec2::new(b.normal.dot(x), b.normal.dot(y));
        let len = m.length();
        if len <= 0.0 {
            return None;
        }
        let m = m / len;
        let level = (b.height - b.normal.dot(o)) / len;
        let side = if b.above { 1.0 } else { -1.0 };
        let on = |p: Point2| (p.to_vec().dot(m) - level).abs() <= zone;
        let facet = swept
            .regions
            .iter()
            .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
            .flat_map(scx_planar::Loop::segments)
            .any(|s| match *s {
                Segment::Arc {
                    centre, start, end, ..
                } if on(start) || on(end) => {
                    let r = start.distance(centre);
                    let past = r - side * (centre.to_vec().dot(m) - level);
                    past <= deviation
                }
                _ => false,
            });
        facet.then_some(Cut {
            normal: b.normal,
            height: Length::from_mm(b.height),
        })
    })
}

/// The first of `bounds` that `swept`'s piece of the mesh (`mesh`) lies in, slanted to the
/// prism's axis (see [`NotParts::SlantedCut`]): a triangle of `mesh` lies in the cut's plane,
/// every corner within `zone` of it, its corners' heights along the axis spread by more than
/// `zone`, and the plane is not along the axis (its normal's part along the axis, over the
/// prism's length, above `zone`). The extrusion predicate takes such a face as a wall when it
/// is thinner than the fit's deviation, and the profile then drops the sliver between the
/// slant and the cap it is read from; the faces a cut makes lie exactly in its plane, so the
/// slant is the piece's own shape, not a tessellated wall's.
fn slanted_cut(mesh: &TriMesh, swept: &Swept, bounds: &[Bound], zone: f64) -> Option<Cut> {
    let z = swept.frame.z().as_vec();
    let length = (swept.span.end.mm() - swept.span.start.mm()).abs();
    bounds.iter().find_map(|b| {
        if b.normal.dot(z).abs() * length <= zone {
            return None;
        }
        let slanted = mesh.triangles().iter().any(|t| {
            let p = t.map(|v| point(mesh, v).to_vec());
            if p.iter().any(|q| (q.dot(b.normal) - b.height).abs() > zone) {
                return false;
            }
            let h = p.map(|q| q.dot(z));
            let (lo, hi) = h
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, u), &x| {
                    (l.min(x), u.max(x))
                });
            hi - lo > zone
        });
        slanted.then_some(Cut {
            normal: b.normal,
            height: Length::from_mm(b.height),
        })
    })
}

/// The shoulders of `mesh`, largest area first (equal areas in axis-key then height
/// order).
fn shoulders(
    mesh: &TriMesh,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Shoulder>, MeshError> {
    struct Group {
        normal: Vec3,
        largest: f64,
        members: Vec<(usize, f64)>,
    }
    poll(stop)?;
    let tris = mesh.triangles();
    charge(budget, tris.len())?;
    let mut groups: BTreeMap<[i64; 3], Group> = BTreeMap::new();
    for (i, t) in tris.iter().enumerate() {
        let [a, b, c] = t.map(|v| point(mesh, v));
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
        let g = groups.entry(key).or_insert(Group {
            normal: n,
            largest: 0.0,
            members: Vec::new(),
        });
        if twice > g.largest {
            g.largest = twice;
            g.normal = n;
        }
        g.members.push((i, twice / 2.0));
    }
    let mut out = Vec::new();
    for g in groups.into_values() {
        // The flat members along the group's axis: (lowest, highest corner height, area).
        let mut flat: Vec<(f64, f64, f64)> = g
            .members
            .iter()
            .filter_map(|&(i, area)| {
                let t = tris.get(i)?;
                let hs = t.map(|v| point(mesh, v).to_vec().dot(g.normal));
                let lo = hs.iter().copied().fold(f64::INFINITY, f64::min);
                let hi = hs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                (hi - lo <= zone).then_some((lo, hi, area))
            })
            .collect();
        flat.sort_by(|a, b| a.0.total_cmp(&b.0));
        // Clusters no wider than the resolution: (lowest, highest, area).
        let mut clusters: Vec<(f64, f64, f64)> = Vec::new();
        for (lo, hi, area) in flat {
            match clusters.last_mut() {
                Some(c) if hi <= c.0 + zone => {
                    c.1 = c.1.max(hi);
                    c.2 += area;
                }
                _ => clusters.push((lo, hi, area)),
            }
        }
        if clusters.len() < 2 {
            continue;
        }
        charge(budget, mesh.positions().len())?;
        let (lo, hi) =
            mesh.positions()
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    let h = p.to_vec().dot(g.normal);
                    (lo.min(h), hi.max(h))
                });
        for (c_lo, c_hi, area) in clusters {
            if c_lo - lo > zone && hi - c_hi > zone {
                out.push(Shoulder {
                    normal: g.normal,
                    height: 0.5 * c_lo + 0.5 * c_hi,
                    area,
                });
            }
        }
    }
    // Stable: equal areas keep the key and height order.
    out.sort_by(|a, b| b.area.total_cmp(&a.area));
    Ok(out)
}

/// Which side of the cut a vertex lies on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Below,
    On,
    Above,
}

/// The vertices of a cut: the mesh's (those on the plane projected onto it) and one per
/// edge cut, keyed by the edge's ends, lower first.
struct Cutting {
    positions: Vec<Point3>,
    side: Vec<Side>,
    height: Vec<f64>,
    crossings: BTreeMap<(u32, u32), u32>,
    normal: Vec3,
    plane: f64,
}

impl Cutting {
    fn side(&self, v: u32) -> Side {
        self.side.get(v as usize).copied().unwrap_or(Side::On)
    }

    /// The point where the edge `a`-`b` (one end each side) meets the plane: a function
    /// of the edge, so both triangles sharing it get one vertex.
    fn crossing(&mut self, a: u32, b: u32) -> u32 {
        let (a, b) = (a.min(b), a.max(b));
        if let Some(&v) = self.crossings.get(&(a, b)) {
            return v;
        }
        let at = |v: u32| self.positions.get(v as usize).copied();
        let h = |v: u32| self.height.get(v as usize).copied().unwrap_or(0.0);
        let (pa, pb) = (
            at(a).unwrap_or(Point3::ORIGIN),
            at(b).unwrap_or(Point3::ORIGIN),
        );
        let (da, db) = (h(a), h(b));
        let p = pa + (pb - pa) * (da / (da - db));
        let p = p - self.normal * (p.to_vec().dot(self.normal) - self.plane);
        let v = u32::try_from(self.positions.len()).unwrap_or(u32::MAX);
        self.positions.push(p);
        self.side.push(Side::On);
        self.height.push(0.0);
        self.crossings.insert((a, b), v);
        v
    }
}

/// The convex polygon `poly` (3 or 4 corners) as a fan from its first corner.
fn fan(poly: &[u32], out: &mut Vec<[u32; 3]>) {
    if let Some((&a, rest)) = poly.split_first() {
        for w in rest.windows(2) {
            if let [b, c] = *w {
                out.push([a, b, c]);
            }
        }
    }
}

/// `mesh` cut at `cut`'s plane, each half capped, as its closed pieces: the lower half's
/// first. Or why the cut gives no pieces.
fn halve(
    mesh: &TriMesh,
    cut: &Shoulder,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<(TriMesh, bool)>, NotParts>, MeshError> {
    poll(stop)?;
    let n = cut.normal;
    let mut c = Cutting {
        positions: Vec::with_capacity(mesh.positions().len()),
        side: Vec::with_capacity(mesh.positions().len()),
        height: Vec::with_capacity(mesh.positions().len()),
        crossings: BTreeMap::new(),
        normal: n,
        plane: cut.height,
    };
    for &p in mesh.positions() {
        let d = p.to_vec().dot(n) - cut.height;
        if d.abs() <= zone {
            c.positions.push(p - n * d);
            c.side.push(Side::On);
            c.height.push(0.0);
        } else {
            c.positions.push(p);
            c.side.push(if d < 0.0 { Side::Below } else { Side::Above });
            c.height.push(d);
        }
    }
    let tris = mesh.triangles();
    charge(budget, tris.len())?;
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    for t in tris {
        let v = t.map(|x| x.0);
        let s = v.map(|x| c.side(x));
        let below = s.contains(&Side::Below);
        let above = s.contains(&Side::Above);
        match (below, above) {
            (false, false) => {
                // In the plane: the half it faces out of.
                let [a, b, d] = v.map(|x| c.positions.get(x as usize).copied());
                let facing = match (a, b, d) {
                    (Some(a), Some(b), Some(d)) => (b - a).cross(d - a).dot(n),
                    _ => 0.0,
                };
                if facing > 0.0 {
                    lower.push(v);
                } else {
                    upper.push(v);
                }
            }
            (true, false) => lower.push(v),
            (false, true) => upper.push(v),
            (true, true) => {
                let (mut lo, mut hi) = (Vec::with_capacity(4), Vec::with_capacity(4));
                for k in 0..3 {
                    let (a, b) = (v.get(k).copied(), v.get((k + 1) % 3).copied());
                    let (Some(a), Some(b)) = (a, b) else { continue };
                    let (sa, sb) = (c.side(a), c.side(b));
                    if sa != Side::Above {
                        lo.push(a);
                    }
                    if sa != Side::Below {
                        hi.push(a);
                    }
                    if matches!(
                        (sa, sb),
                        (Side::Below, Side::Above) | (Side::Above, Side::Below)
                    ) {
                        let x = c.crossing(a, b);
                        lo.push(x);
                        hi.push(x);
                    }
                }
                fan(&lo, &mut lower);
                fan(&hi, &mut upper);
            }
        }
    }
    // The section: the lower half's edges whose reverse it does not have.
    let mut edges: Vec<(u32, u32)> = lower
        .iter()
        .flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])])
        .collect();
    edges.sort_unstable();
    let open: Vec<(u32, u32)> = edges
        .iter()
        .copied()
        .filter(|&(a, b)| edges.binary_search(&(b, a)).is_err())
        .collect();
    charge(budget, open.len())?;
    if open
        .iter()
        .any(|&(a, b)| c.side(a) != Side::On || c.side(b) != Side::On)
    {
        return Err(MeshError::Defect(MeshDefect::SectionOffPlane));
    }
    if !open.is_empty() {
        let mut ends: Vec<u32> = open.iter().flat_map(|&(a, b)| [a, b]).collect();
        ends.sort_unstable();
        ends.dedup();
        let origin = Point3::ORIGIN + n * cut.height;
        let Some(frame) = Frame::new(origin, n, hint(n)) else {
            return Err(MeshError::Defect(MeshDefect::SectionOffPlane));
        };
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let flat: Vec<Point2> = ends
            .iter()
            .map(|&v| {
                let d = c.positions.get(v as usize).copied().unwrap_or(origin) - origin;
                Point2::new(d.dot(x), d.dot(y))
            })
            .collect();
        let local = |v: u32| u32::try_from(ends.binary_search(&v).unwrap_or(0)).unwrap_or(0);
        let segments: Vec<[u32; 2]> = open.iter().map(|&(a, b)| [local(a), local(b)]).collect();
        let cap = match triangulate(&flat, &segments, budget) {
            Ok(t) => t,
            Err(CdtError::Exhausted(e)) => return Err(MeshError::Exhausted(e)),
            Err(e) => return Ok(Err(NotParts::Cap(e))),
        };
        for t in cap {
            let [a, b, d] = t.map(|i| ends.get(i as usize).copied().unwrap_or(0));
            // Counter-clockwise about the normal: out of the lower half.
            lower.push([a, b, d]);
            upper.push([a, d, b]);
        }
    }
    let mut out = Vec::new();
    for (half, above) in [(&lower, false), (&upper, true)] {
        match pieces(&c.positions, half, mesh.accuracy()) {
            Ok(p) => out.extend(p.into_iter().map(|m| (m, above))),
            Err(MeshError::Refused(r)) => return Ok(Err(NotParts::Half(r))),
            Err(e) => return Err(e),
        }
    }
    Ok(Ok(out))
}

/// A piece being built: its positions, triangles, and the map from the half's vertices.
type Building = (Vec<Point3>, Vec<[VertexId; 3]>, BTreeMap<u32, u32>);

/// `triangles` (into `positions`) split into their edge-connected pieces, each with its
/// own vertices in order of first use, checked closed and manifold.
///
/// The pieces carry `accuracy`, their source's: a section's new vertices are computed from
/// the source's, on its own edges.
pub(crate) fn pieces(
    positions: &[Point3],
    triangles: &[[u32; 3]],
    accuracy: Length,
) -> Result<Vec<TriMesh>, MeshError> {
    // Union-find over the triangles, joined across each edge.
    let mut parent: Vec<u32> = (0..u32::try_from(triangles.len()).unwrap_or(u32::MAX)).collect();
    let mut uses: Vec<(u32, u32, u32)> = Vec::with_capacity(triangles.len() * 3);
    for (i, t) in (0_u32..).zip(triangles) {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            uses.push((a.min(b), a.max(b), i));
        }
    }
    uses.sort_unstable();
    for g in uses.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
        if let Some((first, rest)) = g.split_first() {
            for u in rest {
                join(&mut parent, first.2, u.2);
            }
        }
    }
    let mut piece_of: BTreeMap<u32, usize> = BTreeMap::new();
    let mut built: Vec<Building> = Vec::new();
    for (i, t) in (0_u32..).zip(triangles) {
        let root = find(&mut parent, i);
        let k = *piece_of.entry(root).or_insert_with(|| {
            built.push((Vec::new(), Vec::new(), BTreeMap::new()));
            built.len() - 1
        });
        let Some((pos, tri, map)) = built.get_mut(k) else {
            continue;
        };
        let mapped = t.map(|v| {
            *map.entry(v).or_insert_with(|| {
                pos.push(positions.get(v as usize).copied().unwrap_or(Point3::ORIGIN));
                u32::try_from(pos.len() - 1).unwrap_or(u32::MAX)
            })
        });
        tri.push(mapped.map(VertexId));
    }
    let mut out = Vec::with_capacity(built.len());
    for (pos, tri, _) in built {
        let m = TriMesh::checked(pos, tri, accuracy)?;
        m.check_closed()?;
        out.push(m);
    }
    Ok(out)
}

fn find(parent: &mut [u32], mut s: u32) -> u32 {
    while let Some(&p) = parent.get(s as usize) {
        if p == s {
            break;
        }
        let gp = parent.get(p as usize).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(s as usize) {
            *slot = gp;
        }
        s = gp;
    }
    s
}

fn join(parent: &mut [u32], a: u32, b: u32) {
    let (ra, rb) = (find(parent, a), find(parent, b));
    let (lo, hi) = (ra.min(rb), ra.max(rb));
    if let Some(slot) = parent.get_mut(hi as usize) {
        *slot = lo;
    }
}

/// The bodies combined by the n-ary Boolean `op`, its work charged to `budget`, with what it said
/// (its warnings, row `PF4223`).
pub(crate) fn combined(
    bodies: &[&Brep],
    op: BooleanOp,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Brep, Vec<Warning>), MeshError> {
    let Some((first, rest)) = bodies.split_first() else {
        return Err(MeshError::Defect(MeshDefect::SectionOffPlane));
    };
    if rest.is_empty() {
        return Ok(((*first).clone(), Vec::new()));
    }
    let d = join_on(cx, budget, |step| boolean_all(first, rest, op, step))?
        .map_err(MeshError::Boolean)?;
    Ok((d.body, d.report.warnings))
}

/// A failed join may only rule out one form. Transfer what it spent before
/// another form can try, leaving earlier failures in the scratch untouched.
pub(crate) fn join_on(
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    join: impl FnOnce(&mut Cx<'_>) -> Result<Done<NoItems>, BooleanError>,
) -> Result<Result<Done<NoItems>, BooleanError>, MeshError> {
    let settings = cx.settings.with_budget(budget.remaining());
    let before = cx.scratch.unreported();
    let overruns = cx.scratch.overruns();
    let done = join(&mut Cx::new(
        cx.doc, &settings, cx.scratch, cx.stop, cx.trace,
    ));
    let lost = cx.scratch.take_unreported(before);
    budget.record(lost);
    if let Ok(d) = &done {
        budget.record(d.report.work);
    }
    if matches!(done, Err(BooleanError::Cancelled)) {
        return Err(MeshError::Stopped);
    }
    if matches!(done, Err(BooleanError::Exhausted { .. })) || cx.scratch.overruns() != overruns {
        if budget.used() <= budget.limit() {
            budget.record(budget.remaining().saturating_add(1));
        }
        return Err(MeshError::Exhausted(Exhausted {
            limit: budget.limit(),
        }));
    }
    budget.charge(0).map_err(MeshError::Exhausted)?;
    Ok(done)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Removal, WarningKind};
    use scx_planar::Region;

    /// The prism of the rectangle `[x0, x1] x [0, 5]` over `0..5`.
    fn piece(x0: f64, x1: f64, doc: Document) -> Piece {
        let p = Point2::new;
        let pts = [p(x0, 0.0), p(x1, 0.0), p(x1, 5.0), p(x0, 5.0)];
        let segs = (0..4)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
            .collect();
        let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(5.0));
        let made =
            scx_make::prism(&[region], &Frame::WORLD, span, &mut PlainCx::new().cx(&doc)).unwrap();
        Piece {
            made,
            frame: Frame::WORLD,
            span,
        }
    }

    #[test]
    fn a_missed_join_spends_before_the_next_form() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        cx.scratch.note_unreported(13);
        // A's short edge meets a corner of B within resolution of both endpoints.
        // A union or subtraction can refuse after real interference work.
        let block = |lo: [f64; 3], hi: [f64; 3]| {
            let frame = Frame::new(
                Point3::from(lo),
                Vec3::new(0., 0., 1.),
                Vec3::new(1., 0., 0.),
            )
            .unwrap();
            let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
            scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let r = doc.resolution().zone().mm();
        let a = block([0.; 3], [1., 1., 1.5 * r]);
        let b = block([1., 1., 0.75 * r], [2., 2., 1.]);
        for op in [BooleanOp::Union, BooleanOp::Subtract] {
            let attempt = |step: &mut Cx<'_>| scx_boolean::boolean(&a, &b, op, step);
            let mut standalone = PlainCx::new();
            let mut step = standalone.cx(&doc);
            let refusal = attempt(&mut step).unwrap_err();
            let spent = step.scratch.unreported();
            assert!(spent > 2);
            let limit = spent + 5;
            let mut budget = Budget::new(limit);
            budget.record(3);
            assert_eq!(
                join_on(&mut cx, &mut budget, attempt).unwrap().unwrap_err(),
                refusal
            );
            assert_eq!(budget.remaining(), 2);
            assert_eq!(cx.scratch.unreported(), 13);
            let next = combined(&[&a, &b], op, &mut cx, &mut budget);
            assert!(matches!(next, Err(MeshError::Exhausted(e)) if e.limit == limit));
            assert!(budget.used() > limit);
            assert_eq!(cx.scratch.unreported(), 13);
        }
    }

    /// Two pieces a hair apart: the union closes the gap between them and the parts carry
    /// its warning (row `PF4223`; main kept only the union's body).
    #[test]
    fn the_union_of_pieces_a_hair_apart_warns_the_gap_closed() {
        let doc = Document::default();
        for g in [1e-6, 5e-6] {
            let pieces = [piece(0.0, 5.0, doc), piece(5.0 + g, 10.0, doc)];
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let mut budget = cx.budget();
            let bodies: Vec<&Brep> = pieces.iter().map(|e| &e.made.body).collect();
            let (body, warnings) =
                combined(&bodies, BooleanOp::Union, &mut cx, &mut budget).unwrap();
            assert!(
                warnings.iter().any(|w| matches!(
                    w.kind,
                    WarningKind::FeatureRemoved {
                        how: Removal::Closed
                    }
                )),
                "gap {g}: {warnings:?}"
            );
            assert!(!body.removed().is_empty(), "gap {g}: no record");
        }
    }
}
