// Written for solidcorex. Apache-2.0.
//! The general intersector's answer: branches, nodes and touches (research 73 §4.6, §4.7,
//! §4.8).

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::cert::{Cert, Claim, Method, Owed, Reads};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;

use super::net::up;
use crate::analytic::{Contact, Overlap};

/// Where two surfaces meet within their extents, traced by the general method: curves,
/// the points where their ends meet, and isolated points, each in a fixed order (module
/// docs). All four empty is a proof that the surfaces do not meet within the extents
/// (pairs are dropped only by proof), final as the closed forms' `Empty` is.
///
/// Non-exhaustive: later rows may add fields.
#[derive(Clone, Debug, PartialEq, Default)]
#[non_exhaustive]
pub struct Traced {
    /// The curves.
    pub branches: Vec<Branch>,
    /// The points where branch ends meet: crossings, and splits at poles and seams.
    /// [`End::Node`] indexes this list.
    pub nodes: Vec<Node>,
    /// The isolated points.
    pub touches: Vec<Touch>,
    /// Where the surfaces are one surface within the coincidence: the same pieces as the
    /// closed forms' [`Intersection::Coincident`](crate::analytic::Intersection::Coincident)
    /// (convex polygons in both surfaces' uv, vertex for vertex), or a region bounded by what
    /// the caller cut the patches from ([`SharedRegion`]). A region lies here and not in `branches` when the surfaces
    /// agree over it: a curve is only where they cross or touch alone. The method that proves
    /// it (a field with every coefficient zero within its bound, row `SM6a`) puts it here;
    /// none does before that.
    pub coincident: Vec<SharedRegion>,
    /// What a result built from this answer owes for a retry the tracing took, `None` where it
    /// took none: [`Owed::ScxRetry`] where a crossing run's branch was written by the dense
    /// cubic after the march's proof of it refused or missed the bar (row PF1216, scx's own
    /// fallback; the pin has no twin). The branches stand on their certificates either way;
    /// [`Owed::BoundaryPlaneMeetings`] or [`Owed::MeetingOverlapSampled`] where the boundary
    /// plane test kept the rims' meetings as the pin's search finds them, unproved (`plane`);
    /// [`Owed::BandNode`] where a node square was read on a field made again about it that
    /// lies within its exact band (row PF2450).
    /// A caller holding the operation's `cx` notes it there (`scx_brep::op::Scratch::owe`).
    pub owed: Option<Owed>,
    /// The strips thinner than the resolution that a branch along a patch's side stands in
    /// for (row PF3006): where a side lies along the other patch within the coincidence and
    /// the surfaces cross beside it, not on it, the side is the curve and the sliver between
    /// it and their crossing is left out. A caller that builds from the answer records each
    /// as removed.
    pub strips: Vec<Strip>,
}

/// A sliver between a patch's side, taken as the curve, and the surfaces' crossing beside it
/// ([`Traced::strips`]): an upper bound on its area on the side's own patch, and a point of
/// it. Its two walls stand at most the coincidence apart.
///
/// The area is sampled (`Owed::RimStripWidth`): the side's length by chords, and the width,
/// at stations along the side, as the walls' distance at the side over the rate at which
/// they close across it, at most the patch's own width there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Strip {
    /// The bound on its area, mm².
    pub area: f64,
    /// A point of the side beside it, its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
}

/// A region where two surfaces are one, by what bounds it.
#[derive(Clone, Debug, PartialEq)]
pub enum SharedRegion {
    /// This polygon.
    Polygon(Overlap),
    /// The edges of the faces on the two patches: every place inside both faces beside these
    /// points, each given on the first surface and on the second (row PF694). The points are on
    /// the region's outline, one on each side of a patch that bounds it, and none is inside it.
    InBothFaces(Vec<[Point2; 2]>),
}

impl SharedRegion {
    /// The same region, the two surfaces the other way about.
    #[must_use]
    pub(super) fn turned(self) -> Self {
        match self {
            Self::Polygon(Overlap { on_a, on_b }) => Self::Polygon(Overlap {
                on_a: on_b,
                on_b: on_a,
            }),
            Self::InBothFaces(at) => {
                Self::InBothFaces(at.into_iter().map(|[a, b]| [b, a]).collect())
            }
        }
    }
}

impl Traced {
    /// Whether the surfaces do not meet within the extents (proved).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.branches.is_empty()
            && self.nodes.is_empty()
            && self.touches.is_empty()
            && self.coincident.is_empty()
    }

    /// The same answer for the operands the other way round, as the march writes it when it
    /// runs them swapped (`march::assemble`): each branch reversed on the mirrored knots
    /// `T - t`, its pcurves and their bounds swapped, its ends reversed and their rims
    /// swapped; every node's, touch's and region's uv swapped. `None` where a pcurve is not
    /// a B-spline (a chart inverse on an analytic side), which has no such mirror here: only
    /// an answer over two NURBS patches is turned ([`super::traced_here`]).
    pub(super) fn turned(self) -> Option<Self> {
        let branches = self
            .branches
            .into_iter()
            .map(Branch::turned)
            .collect::<Option<Vec<_>>>()?;
        let swap = |[a, b]: [Point2; 2]| [b, a];
        Some(Self {
            branches,
            nodes: self
                .nodes
                .into_iter()
                .map(|n| Node {
                    uv: swap(n.uv),
                    ..n
                })
                .collect(),
            touches: self
                .touches
                .into_iter()
                .map(|t| Touch {
                    uv: swap(t.uv),
                    ..t
                })
                .collect(),
            coincident: self
                .coincident
                .into_iter()
                .map(SharedRegion::turned)
                .collect(),
            owed: self.owed,
            strips: self
                .strips
                .into_iter()
                .map(|t| Strip {
                    uv: swap(t.uv),
                    ..t
                })
                .collect(),
        })
    }
}

/// `c` reversed on the mirrored knots `T - t` (its domain `[0, T]` kept), its control points
/// and weights reversed: the march's own reversal (`march::assemble`), bit for bit.
fn mirrored<const D: usize>(c: &NurbsCurve<D>) -> Option<NurbsCurve<D>> {
    let k = c.knots();
    let (lo, hi) = (*k.first()?, *k.last()?);
    let knots = k.iter().rev().map(|x| hi - (x - lo)).collect();
    let mut points = c.points().to_vec();
    points.reverse();
    let weights = c.weights().map(|w| w.iter().rev().copied().collect());
    let kv = scx_nurbs::KnotVector::new(c.degree(), knots).ok()?;
    NurbsCurve::new(kv, points, weights).ok()
}

/// One curve of a traced intersection: a 3D B-spline and a pcurve on each surface, all on
/// one parameter (73 §4.7b), with the certificate that bounds them (73 §4.8).
///
/// The parameter is the 3D curve's over its knots' domain. A pcurve that is a B-spline
/// shares the 3D curve's knot vector (the pin's invariant 4); one on an analytic surface may
/// instead be that surface's closed-form chart inverse of the 3D curve (73 §4.7b), exact at
/// the same parameter, and one fitted to a patch's side (row PF693) has its own knots over the
/// 3D curve's domain. The curve runs along `n_a x n_b`, as the closed forms' do; one along
/// which the surfaces touch runs either way.
#[derive(Clone, Debug, PartialEq)]
pub struct Branch {
    /// The curve in space.
    pub curve: Arc<NurbsCurve<3>>,
    /// Its uv on the first surface, then on the second.
    pub pcurves: [Curve2; 2],
    /// Where it starts and ends.
    pub ends: Ends,
    /// The proved bounds.
    pub certificate: Certificate,
}

/// Where a branch starts and ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Ends {
    /// A closed loop: its end is its start, and it meets no node.
    Closed,
    /// An arc from `start` to `end` (along the curve's parameter).
    Open {
        /// Where the parameter's low end lies.
        start: End,
        /// Where the parameter's high end lies.
        end: End,
    },
}

/// One end of an open branch.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum End {
    /// It leaves the extents there, across the boundary of the one named.
    Rim(Rim),
    /// It meets node `.0` of [`Traced::nodes`].
    Node(usize),
}

/// Which extent's boundary a branch leaves across.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Rim {
    /// The first surface's.
    A,
    /// The second surface's.
    B,
    /// Both at once (within the coincidence): a corner where the boundaries meet.
    Both,
}

/// A point where branch ends meet, with its uv on each surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    /// The point.
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
    /// Why the branches split there.
    pub kind: NodeKind,
}

/// Why branches meet at a node.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NodeKind {
    /// Two branches cross: a collinear-normal point within the coincidence whose relative
    /// form `II_A - II_B` is indefinite (Steinmetz, Viviani, Villarceau; 73 §4.6). Four arcs
    /// leave it along the form's null directions. A vertex of any edge through it.
    Crossing,
    /// A branch passes through a pole or apex of one surface, where that surface's uv is
    /// not continuous: split there, two arcs.
    Pole,
    /// A branch crosses a periodic seam of one surface's uv: split there, two arcs.
    Seam,
    /// A branch runs into a curve the answer holds along a side of one patch (a stretch where
    /// that side lies along the other patch): the stretch is split there, three arcs.
    Stretch,
    /// Branches of a tangent curve meet: a contact of order above 2 from which more than two
    /// branches leave along which the surfaces touch (the pin's tangent curve pass marches
    /// each from it). A vertex of any edge through it. Sampled only (`Owed::TangentTrace`).
    Tangent,
}

impl NodeKind {
    /// Whether branches meet here as curves of their own: a vertex of any edge through it
    /// ([`Self::Crossing`], [`Self::Tangent`] and [`Self::Stretch`]). A [`Self::Pole`] or
    /// [`Self::Seam`] only splits one curve for a surface's uv.
    #[must_use]
    pub const fn meets(self) -> bool {
        matches!(self, Self::Crossing | Self::Tangent | Self::Stretch)
    }
}

/// An isolated point: the surfaces touch there (a definite relative form within the
/// coincidence, at the deepest point, as the closed forms' depth rule places it), or meet
/// in a loop no larger than the coincidence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Touch {
    /// The point.
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
}

impl Branch {
    /// The branch for the operands the other way round ([`Traced::turned`]).
    fn turned(self) -> Option<Self> {
        let flip = |p: &Curve2| match p {
            Curve2::Nurbs(n) => mirrored(n).map(|m| Curve2::Nurbs(Arc::new(m))),
            _ => None,
        };
        let [pa, pb] = &self.pcurves;
        let pcurves = [flip(pb)?, flip(pa)?];
        let turn = |e: End| match e {
            End::Rim(Rim::A) => End::Rim(Rim::B),
            End::Rim(Rim::B) => End::Rim(Rim::A),
            other => other,
        };
        let ends = match self.ends {
            Ends::Closed => Ends::Closed,
            Ends::Open { start, end } => Ends::Open {
                start: turn(end),
                end: turn(start),
            },
        };
        let [a, b] = self.certificate.on_surface;
        Some(Self {
            curve: Arc::new(mirrored(&self.curve)?),
            pcurves,
            ends,
            certificate: Certificate {
                on_surface: [b, a],
                ..self.certificate
            },
        })
    }

    /// How the surfaces meet along it: what its certificate claims.
    #[must_use]
    pub const fn contact(&self) -> Contact {
        match self.certificate.curve {
            CurveBound::ToIntersection(_) => Contact::Transversal,
            CurveBound::ToSurfaces(_) => Contact::Tangent,
        }
    }
}

/// What is proved of a branch's 3D curve. The two claims are kept apart because the second
/// does not give the first: where the surfaces touch, the intersection itself may be empty,
/// or `sqrt(bound R)` away (a flat wall 0.99e-6 deep in a cylinder of radius 10 crosses it
/// 4.4e-3 from the contact, row `PF816`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CurveBound {
    /// The surfaces cross: a unique true intersection point lies within this of the curve,
    /// on the plane across it, at every parameter.
    ToIntersection(Length),
    /// The surfaces touch: the curve lies within this of each surface.
    ToSurfaces(Length),
}

impl CurveBound {
    /// The curve lies within this of each surface: what both claims give.
    #[must_use]
    pub const fn to_surfaces(self) -> Length {
        match self {
            Self::ToIntersection(d) | Self::ToSurfaces(d) => d,
        }
    }

    /// What holds of a curve joined from one of each bound: the larger, and the claim of
    /// the intersection only where both make it.
    #[must_use]
    pub fn join(self, o: Self) -> Self {
        let d = self.to_surfaces().max(o.to_surfaces());
        match (self, o) {
            (Self::ToIntersection(_), Self::ToIntersection(_)) => Self::ToIntersection(d),
            (Self::ToSurfaces(_), _) | (_, Self::ToSurfaces(_)) => Self::ToSurfaces(d),
        }
    }

    /// The same claim with `f` of its bound.
    #[must_use]
    pub(super) fn map(self, f: impl Fn(Length) -> Length) -> Self {
        match self {
            Self::ToIntersection(d) => Self::ToIntersection(f(d)),
            Self::ToSurfaces(d) => Self::ToSurfaces(f(d)),
        }
    }

    /// The claim as a record holds it, reading `reads` (the curve and both surfaces): a
    /// crossing by [`Method::Krawczyk`], a contact by its field's coefficients.
    #[must_use]
    pub const fn cert(self, reads: Reads) -> Cert {
        let (claim, bound, method) = match self {
            Self::ToIntersection(d) => (Claim::CurveToIntersection, d, Method::Krawczyk),
            Self::ToSurfaces(d) => (Claim::CurveOnSurfaces, d, Method::Bernstein),
        };
        Cert {
            claim,
            bound,
            method,
            reads,
        }
    }
}

/// The proved bounds of a branch (73 §4.8), over every knot span: the residual of its
/// pcurves on their surfaces, enclosed, and what holds of the 3D curve. Rounding is included
/// in each.
///
/// The body layer stores them as `Basis::Certified` records with the inputs' keys
/// ([`CurveBound::cert`], [`OnSurface::cert`]); this crate knows no keys.
///
/// Non-exhaustive: row SM8 may keep per-span bounds as a field.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Certificate {
    /// The 3D curve's bound.
    pub curve: CurveBound,
    /// Each pcurve's residual on its surface, against the 3D curve: the first surface's,
    /// then the second's.
    pub on_surface: [OnSurface; 2],
    /// The tighter bound a crossing's curve holds away from the nodes it ends at, where
    /// `curve` is the looser bound of its spans beside a node (row PF2451); `None` where
    /// `curve` holds as tightly everywhere.
    pub away: Option<Away>,
    /// Where a side was read through a net standing for its surface within a stated gap
    /// ([`intersect_read`](super::intersect_read), row PF2656): how far a crossing of the
    /// surfaces the reads stand for lies from the curve, piece by piece ([`Definitions`]).
    /// `curve` and `on_surface` stay the bounds against the reads, which the tracing's own
    /// bars judge. A piece with no such bound (a span proved by another bound, a node's or a
    /// corner's bracket, which holds of the reads only) has an infinite one. `None` where no
    /// gap was stated, or no piece has a bound.
    pub definitions: Option<Definitions>,
}

/// How far a crossing of the surfaces two reads stand for lies from a traced curve (row
/// PF2656, [`Certificate::definitions`]): on the plane across the curve, at every point, a
/// crossing of the surfaces stood for lies within the bound of a piece whose box holds the
/// point. Each piece is one of the march's spans, proved by the Krawczyk test with each side's
/// residual widened by its gap (the same-uv gap moves the surfaces' crossing by
/// `|Y| (e_a + e_b)`, `Y` the test's inverse Jacobian, whatever their angle); it proves
/// existence, not uniqueness, of that crossing. Every point of the curve lies in some piece's
/// box, so a part of the curve within a box takes the largest bound of the pieces meeting it
/// ([`Self::over`]): a section along a steep crease does not take a shallow flank's bound
/// from the same branch.
#[derive(Clone, Debug, PartialEq)]
pub struct Definitions {
    /// The largest piece's bound: what holds at every point of the curve.
    pub within: Length,
    /// The pieces: a box (low and high corners, axis-aligned) holding a piece of the curve,
    /// and the bound at every point of the curve in that piece (infinite where none is
    /// proved).
    pub pieces: Arc<[(Point3, Point3, Length)]>,
}

impl Definitions {
    /// The bound over `pieces`: `None` where there are none.
    #[must_use]
    pub fn of(pieces: Vec<(Point3, Point3, Length)>) -> Option<Self> {
        let within = pieces.iter().map(|p| p.2).reduce(Length::max)?;
        Some(Self {
            within,
            pieces: pieces.into(),
        })
    }

    /// The same claims with `f` of each bound (the boxes kept).
    #[must_use]
    pub fn map(&self, f: impl Fn(Length) -> Length) -> Self {
        Self {
            within: f(self.within),
            pieces: self
                .pieces
                .iter()
                .map(|&(lo, hi, l)| (lo, hi, f(l)))
                .collect(),
        }
    }

    /// The claims of the curve moved by at most `d` (mm) anywhere: each box grown by `d`
    /// (rounded up), each bound by `d`, as a point of the moved curve lies within `d` of a
    /// point of a piece.
    #[must_use]
    pub fn moved(&self, d: f64) -> Self {
        let pieces = self
            .pieces
            .iter()
            .map(|&(a, b, l)| {
                (
                    Point3::new(
                        (a.x - d).next_down(),
                        (a.y - d).next_down(),
                        (a.z - d).next_down(),
                    ),
                    Point3::new(
                        (b.x + d).next_up(),
                        (b.y + d).next_up(),
                        (b.z + d).next_up(),
                    ),
                    Length::from_mm(up(l.mm() + d)),
                )
            })
            .collect();
        Self {
            within: Length::from_mm(up(self.within.mm() + d)),
            pieces,
        }
    }

    /// The claims of two curves joined into one: every piece of each.
    #[must_use]
    pub fn joined(&self, o: &Self) -> Self {
        Self {
            within: self.within.max(o.within),
            pieces: self.pieces.iter().chain(o.pieces.iter()).copied().collect(),
        }
    }

    /// The bound that holds at every point of the curve inside the box from `lo` to `hi`:
    /// the largest bound of the pieces whose boxes meet it (a point of the curve lies in some
    /// piece's box, and that box meets any box the point lies in). [`Self::within`] for a box
    /// that is not one (a corner not finite, or `lo` past `hi`), or that no piece meets.
    #[must_use]
    pub fn over(&self, lo: Point3, hi: Point3) -> Length {
        if !(lo.x <= hi.x && lo.y <= hi.y && lo.z <= hi.z) {
            return self.within;
        }
        self.pieces
            .iter()
            .filter(|(a, b, _)| {
                a.x <= hi.x
                    && lo.x <= b.x
                    && a.y <= hi.y
                    && lo.y <= b.y
                    && a.z <= hi.z
                    && lo.z <= b.z
            })
            .map(|p| p.2)
            .reduce(Length::max)
            .unwrap_or(self.within)
    }
}

/// What a crossing branch's 3D curve holds outside balls about the nodes it ends at (row
/// PF2451). Beside a crossing node the surfaces are tangent, so no span touching the node is
/// proved by the Krawczyk test: such a span is bounded by its reach from the node plus the
/// node's own distance from the intersection, while every other span is proved to the test's
/// bound. Each ball holds a node-side span whole (its centre the node, its radius the farthest
/// of the span's Bézier points from it, so the span lies in it), so a point of the curve
/// outside every ball lies on a span the test proved.
///
/// The balls are points in space, not parameters, so they hold through a reversal,
/// a reparametrisation or a cut of the curve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Away {
    /// A unique true intersection point lies within this of every point of the curve outside
    /// the balls, on the plane across the curve there (as [`CurveBound::ToIntersection`]).
    pub within: Length,
    /// The balls: centre and radius; at most one per end of the branch.
    pub balls: [Option<(Point3, Length)>; 2],
}

impl Away {
    /// The same claim with `f` of its bound.
    #[must_use]
    pub fn map(self, f: impl Fn(Length) -> Length) -> Self {
        Self {
            within: f(self.within),
            ..self
        }
    }

    /// The bound that holds at every point of a box from `lo` to `hi` (axis-aligned) on the
    /// curve: [`Self::within`] where the box lies outside every ball, else `None` (the
    /// curve's whole bound applies). The box's nearest point to a centre is compared with the
    /// radius, rounded so that a box touching a ball counts as inside it.
    #[must_use]
    pub fn outside(&self, lo: Point3, hi: Point3) -> Option<Length> {
        if !(lo.x <= hi.x && lo.y <= hi.y && lo.z <= hi.z) {
            return None;
        }
        let clear = self.balls.iter().flatten().all(|&(c, r)| {
            let nearest = Point3::new(
                c.x.clamp(lo.x, hi.x),
                c.y.clamp(lo.y, hi.y),
                c.z.clamp(lo.z, hi.z),
            );
            (c - nearest).length() * (1.0 - 4.0 * f64::EPSILON) > r.mm()
        });
        clear.then_some(self.within)
    }
}

/// A pcurve's bound on its surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OnSurface {
    /// The surface's closed-form chart inverse of the 3D curve: exact, no record (an exact
    /// kind carries none).
    Exact,
    /// `|S(p(t)) - c(t)|` is at most this, by an interval Bernstein or mean-value
    /// enclosure of the composition over each span.
    Within(Length),
}

impl OnSurface {
    /// The claim as a record holds it ([`Claim::PcurveOnSurface`] by [`Method::Interval`],
    /// reading `reads`), or `None` for an exact pcurve, which carries no record.
    #[must_use]
    pub const fn cert(self, reads: Reads) -> Option<Cert> {
        match self {
            Self::Exact => None,
            Self::Within(bound) => Some(Cert {
                claim: Claim::PcurveOnSurface,
                bound,
                method: Method::Interval,
                reads,
            }),
        }
    }
}
