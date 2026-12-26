// Written for solidcorex. Apache-2.0.
//! The general intersector's answer: branches, nodes and touches (research 73 §4.6, §4.7,
//! §4.8).

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use super::net::up;
use super::touch_end::AtRim;
use crate::analytic::{Contact, Overlap};

/// Where two surfaces meet within their extents, traced by the general method: curves,
/// the points where their ends meet, and isolated points, each in a fixed order (module
/// docs). All four empty is a proof that the surfaces do not meet within the extents
/// (pairs are dropped only by proof), final as the closed forms' `Empty` is, but for a
/// meeting that stays within a few tolerances of an extent's side, its curves within half the
/// tolerance of each other: the field path drops one there (`zeros`' node groups on the rim).
///
/// Non-exhaustive: later rows may add fields.
#[derive(Clone, Debug, PartialEq, Default)]
#[non_exhaustive]
#[allow(clippy::struct_excessive_bools)] // debts independent of each other, each on its own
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
    /// lies within its exact band, unless a proved crossing tangency covers it and no tangent
    /// floor joins the answer (row PF2450); [`Owed::BesideTangent`] where [`Traced::beside`] is all it owes.
    /// One kind: all of them are [`Traced::debts`].
    /// A caller holding the operation's `cx` notes it there (`scx_brep::op::Scratch::owe`).
    ///
    /// Where the answer owes several, the least kind; the rest are in `also`. A caller that records
    /// what it is told records them all ([`Traced::debts`], row PF7569).
    pub owed: Option<Owed>,
    /// What the answer owes beside `owed`, each kind once, in order; empty where `owed` is `None`.
    pub also: Vec<Owed>,
    /// Whether the branches are tangent curves alone and the wall may meet the plane beside them
    /// ([`Owed::BesideTangent`], row PF7402), whatever else the tracing owes.
    pub beside: bool,
    /// Whether the answer owes [`Owed::StartUnheld`] too, beside [`Self::owed`] (row PF7637): a
    /// start the sides' search found is not shown to be on a branch, and is no meeting shown to be
    /// lost. Either the patches are not shown to meet there, or its distance from the branches
    /// decides nothing, or they meet there and a side stays within the tolerance of the other patch
    /// all the way from a branch's end to it: one contact, which may hold a second curve's start.
    /// Only a sampled answer has it. [`Self::debts`] lists both.
    pub start_unheld: bool,
    /// Whether the answer owes [`Owed::NodeArmUnread`] too, beside [`Self::owed`] (row PF7767):
    /// an arm of a crossing node on a patch's side is neither on a branch nor proved to leave the
    /// patches. [`Self::debts`] lists it.
    pub arm_unread: bool,
    /// Whether the answer owes [`Owed::FoundCurveEnd`], whatever [`Self::owed`] holds, which is the
    /// lowest code alone (row PF7767): a place near a crossing node was taken for the node's own by
    /// its reach. [`Self::debts`] lists it, once.
    pub found_end: bool,
    /// The strips thinner than the resolution that a branch along a patch's side stands in
    /// for (row PF3006): where a side lies along the other patch within the coincidence and
    /// the surfaces cross beside it, not on it, the side is the curve and the sliver between
    /// it and their crossing is left out. A caller that builds from the answer records each
    /// as removed.
    pub strips: Vec<Strip>,
    /// Whether a meeting of two fitted nets beside a line they touch along was left out as their
    /// fits' own errors, read at points (row PF7882): a result built from this answer owes
    /// [`Owed::RimStripWidth`] for it. Apart from `owed`, which holds one debt and may be taken.
    /// Only a caller that tells the nets' gaps ([`super::intersect_crossing_under`]) gets it.
    pub by_fits: bool,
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
    /// Adds `kind` to what the answer owes.
    pub(super) fn owe(&mut self, kind: Owed) {
        let own = self.owed.into_iter().chain(self.also.iter().copied());
        let mut all: Vec<Owed> = own.chain([kind]).collect();
        all.sort_unstable();
        all.dedup();
        let mut all = all.into_iter();
        self.owed = all.next();
        self.also = all.collect();
    }

    /// Every proof a result built from this answer owes for the tracing, each kind once:
    /// [`Self::owed`], what is in [`Self::also`], [`Owed::StartUnheld`] where
    /// [`Self::start_unheld`], [`Owed::RimStripWidth`] where a sliver was left out (`strips`) or a
    /// meeting was (`by_fits`), whatever `owed` holds, [`Owed::BesideTangent`] where the surfaces may
    /// meet beside its tangent curves ([`Self::beside`]), [`Owed::NodeArmUnread`] where
    /// [`Self::arm_unread`], [`Owed::FoundCurveEnd`] where [`Self::found_end`], and what its nodes owe ([`Node::owed`]: an
    /// arm that was read says which branches there are, whatever the certificates of the branches
    /// say of their own fit).
    pub fn debts(&self) -> impl Iterator<Item = Owed> + '_ {
        let own = self.owed.into_iter().chain(self.also.iter().copied());
        let read = !self.strips.is_empty() || self.by_fits;
        let beside = [
            (self.start_unheld, Owed::StartUnheld),
            (read, Owed::RimStripWidth),
            (self.beside, Owed::BesideTangent),
            (self.arm_unread, Owed::NodeArmUnread),
            (self.found_end, Owed::FoundCurveEnd),
        ];
        let named = |kind: Owed| self.owed == Some(kind) || self.also.contains(&kind);
        let beside = beside.into_iter().filter(move |&(on, k)| on && !named(k));
        let arm = (self.nodes.iter().find_map(|n| n.owed)).filter(|&kind| !named(kind));
        own.chain(beside.map(|(_, kind)| kind)).chain(arm)
    }

    /// Notes that the surfaces may meet beside the tangent curves; what is owed already stays.
    pub(super) fn may_meet_beside(&mut self) {
        self.beside = true;
        self.owed = self.owed.or(Some(Owed::BesideTangent));
    }

    /// [`Self::debts`] as the basis of a record built from this answer, all of them; `None` where
    /// nothing is owed.
    #[must_use]
    pub fn basis(&self) -> Option<Basis> {
        self.debts()
            .map(|owed| Basis::Sampled { owed })
            .reduce(Basis::join)
    }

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
            also: self.also,
            beside: self.beside,
            start_unheld: self.start_unheld,
            by_fits: self.by_fits,
            arm_unread: self.arm_unread,
            found_end: self.found_end,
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

impl Branch {
    /// Where the curve crosses the sphere of radius `r` about `at`, every time it does: each piece
    /// between two knots is halved until its control points prove it wholly inside, wholly outside, or
    /// only nearing `at` or only leaving it.
    ///
    /// Which side of the sphere a point is on is read off its enclosure. Where that does not tell, the
    /// pieces that near or leave `at` are read on as one until it does: one crossing where the two ends
    /// told lie on either side, none where they do not. `None` for a rational curve, for one that starts,
    /// ends or turns where its side is not told, and where a part a millionth of `r` long is none of
    /// these (one that touches the sphere).
    // perf: only the pieces that come within their own length of the sphere are halved.
    pub(super) fn crosses(&self, at: Point3, r: f64) -> Option<Vec<AtRim>> {
        let sphere = Sphere::new(at, r);
        let c = Curve::Nurbs(self.curve.clone());
        let out = |t: f64| c.point(t) - at;
        let mut ts = self.curve.knot_vector().knots().to_vec();
        ts.dedup();
        let mut left: Vec<(f64, f64)> =
            ts.iter().copied().zip(ts.iter().copied().skip(1)).collect();
        left.reverse();
        let mut found = Vec::new();
        // the side of the point the pieces read so far end at, where it is told
        let mut last: Option<bool> = None;
        let mut run: Option<Run> = None;
        while let Some((lo, hi)) = left.pop() {
            let ps = self.about(at, lo, hi)?;
            let m = 0.5 * (lo + hi);
            // wholly on one side, or its way and the sides of its ends
            let (starts, way, ends) = if let Some(side) = sphere.holds(&ps, out(m)) {
                (Some(side), None, Some(side))
            } else if let Some(leaves) = one_way(&ps) {
                let side = |p: Option<&Iv3>| p.and_then(|p| sphere.outside(p));
                (side(ps.first()), Some(leaves), side(ps.last()))
            } else {
                if (out(hi) - out(lo)).length() <= 1e-6 * r || m <= lo || m >= hi {
                    return None;
                }
                left.extend([(m, hi), (lo, m)]);
                continue;
            };
            // told at its start, the pieces before it end there
            if let (Some(now), Some(Run { from, pieces, .. })) =
                (starts, run.take_if(|_| starts.is_some()))
                && now != from
            {
                found.push(self.one_crossing(&sphere, from, pieces)?);
            }
            last = starts.or(last);
            let Some(leaves) = way else {
                last = ends;
                continue;
            };
            let mut on = match run.take() {
                Some(r) if r.leaves != leaves => return None,
                Some(r) => r,
                None => Run {
                    leaves,
                    from: last?,
                    pieces: Vec::new(),
                },
            };
            on.pieces.push((lo, hi));
            match ends {
                Some(now) if now != on.from => {
                    found.push(self.one_crossing(&sphere, on.from, on.pieces)?);
                }
                Some(_) => {}
                None => run = Some(on),
            }
            last = ends;
        }
        run.is_none().then_some(found)
    }

    /// The control points from `at` over `lo..hi`, a piece between two knots.
    fn about(&self, at: Point3, lo: f64, hi: f64) -> Option<Vec<Iv3>> {
        let centre = [at.x, at.y, at.z].map(Ivl::from);
        let ps = self.curve.bezier_points(lo, hi)?;
        Some(ps.into_iter().map(|p| less(p, centre)).collect())
    }

    /// The one crossing of `sphere` over `pieces`, each on from the one before, which start on its side
    /// `from`, end on the other and near or leave its centre all along. They are cut down at points whose
    /// side is told, until they are a thousandth of its radius long; one that is not told parts a piece,
    /// and both stay. The crossing is held by the control points of what is left, however long that is.
    fn one_crossing(
        &self,
        sphere: &Sphere,
        from: bool,
        mut pieces: Vec<(f64, f64)>,
    ) -> Option<AtRim> {
        /// Halvings: enough for a piece of any length, with some whose middle is not told.
        const HALVED: u32 = 128;
        let c = Curve::Nurbs(self.curve.clone());
        for _ in 0..HALVED {
            let long = |&(lo, hi): &(f64, f64)| (c.point(hi) - c.point(lo)).length();
            let all: f64 = pieces.iter().map(long).sum();
            let (i, _) =
                (pieces.iter().map(long).enumerate()).max_by(|(_, x), (_, y)| x.total_cmp(y))?;
            let &(lo, hi) = pieces.get(i)?;
            let m = 0.5 * (lo + hi);
            if all <= 1e-3 * sphere.r || m <= lo || m >= hi {
                break;
            }
            match sphere.outside(self.about(sphere.at, lo, m)?.last()?) {
                Some(side) if side == from => {
                    pieces.splice(..=i, [(m, hi)]);
                }
                Some(_) => {
                    pieces.splice(i.., [(lo, m)]);
                }
                None => {
                    pieces.splice(i..=i, [(lo, m), (m, hi)]);
                }
            }
        }
        let mut points = Vec::new();
        for (lo, hi) in pieces {
            points.extend(self.about(sphere.at, lo, hi)?);
        }
        AtRim::within(&points)
    }
}

/// Pieces of a curve, each on from the one before, that end where the side of a sphere is not told
/// ([`Branch::crosses`]).
struct Run {
    /// Whether they leave its centre all along, or near it.
    leaves: bool,
    /// Whether they start outside it.
    from: bool,
    /// Their parameters.
    pieces: Vec<(f64, f64)>,
}

/// A point, or a step, from a sphere's centre, enclosed.
type Iv3 = [Ivl; 3];

fn dot([a, b, c]: Iv3, [x, y, z]: Iv3) -> Ivl {
    a * x + b * y + c * z
}

fn less([a, b, c]: Iv3, [x, y, z]: Iv3) -> Iv3 {
    [a - x, b - y, c - z]
}

/// The sphere a curve is read against ([`Branch::crosses`]).
struct Sphere {
    at: Point3,
    r: f64,
    /// Its radius squared, enclosed.
    square: Ivl,
}

impl Sphere {
    fn new(at: Point3, r: f64) -> Self {
        Self {
            at,
            r,
            square: Ivl::from(r).square(),
        }
    }

    /// Whether the point `p` from the centre is outside; `None` where its enclosure does not tell.
    fn outside(&self, p: &Iv3) -> Option<bool> {
        let [x, y, z] = p.map(Ivl::square);
        let far = x + y + z;
        if far.lo > self.square.hi {
            Some(true)
        } else {
            (far.hi < self.square.lo).then_some(false)
        }
    }

    /// Whether the piece of control points `ps` is wholly outside, past the plane that touches the
    /// sphere on the way to `mid`, a point by it; `Some(false)` where it is wholly inside, and `None`
    /// where neither is proved.
    fn holds(&self, ps: &[Iv3], mid: Vec3) -> Option<bool> {
        if ps.iter().all(|p| self.outside(p) == Some(false)) {
            return Some(false);
        }
        let way = Vec3::from(mid.normalized()?);
        let way = [way.x, way.y, way.z].map(Ivl::from);
        let r = Ivl::from(self.r) * dot(way, way).sqrt();
        (ps.iter().all(|&p| dot(p, way).lo > r.hi)).then_some(true)
    }
}

/// Whether the piece of control points `ps` leaves the origin all along (`Some(true)`) or nears it all
/// along: half the rate of its distance's square is a mean of the points' products with the steps
/// between them, with weights above 0, at every parameter. `None` where they have no one sign.
fn one_way(ps: &[Iv3]) -> Option<bool> {
    let steps: Vec<Iv3> = (ps.iter().zip(ps.iter().skip(1)))
        .map(|(&a, &b)| less(b, a))
        .collect();
    let each = |told: fn(Ivl) -> bool| {
        !steps.is_empty() && ps.iter().all(|&p| steps.iter().all(|&s| told(dot(p, s))))
    };
    if each(|x| x.lo > 0.0) {
        Some(true)
    } else {
        each(|x| x.hi < 0.0).then_some(false)
    }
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
    /// What the branches owe for how they leave it: [`Owed::NodeArmRead`] where the first step of
    /// one was read, not proved ([`Traced::owed`] names one debt of the answer, not its place).
    pub owed: Option<Owed>,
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
        Some(Self {
            curve: Arc::new(mirrored(&self.curve)?),
            pcurves,
            ends,
            certificate: self.certificate.turned(),
        })
    }

    /// Why it states no distance from the crossing it runs along: `None` where it states one, or
    /// where the surfaces touch.
    #[must_use]
    pub const fn withheld(&self) -> Option<Withheld> {
        let c = &self.certificate;
        match (c.curve, &c.walls) {
            (CurveBound::ToIntersection(_), _) | (_, None) => None,
            _ if c.displaced => Some(Withheld::Displaced),
            _ if c.at_cut => Some(Withheld::Cut),
            _ => Some(Withheld::Strip),
        }
    }

    /// How the surfaces meet along it: what its certificate claims. A branch through a
    /// crossing strip ([`Certificate::walls`]) claims only [`CurveBound::ToSurfaces`] (its
    /// spans proved against the walls are bound by their distance to both, PF3776), but the
    /// surfaces cross there: it is [`Contact::Transversal`]. So is one over the cut of a net whose
    /// rows are apart ([`Withheld::Cut`]).
    #[must_use]
    pub const fn contact(&self) -> Contact {
        match self.certificate.curve {
            CurveBound::ToIntersection(_) => Contact::Transversal,
            CurveBound::ToSurfaces(_) if self.certificate.walls.is_some() => Contact::Transversal,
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
    ///
    /// Along a side of a patch the true point may lie past the side by no more than this, on
    /// the patch's own polynomials run on: two walls that share a rim to rounding cross there,
    /// though the stored patches may part by a rounding. A side whose field is zero to its
    /// rounding has this claim by a proof that the field crosses zero at every place along it
    /// (`zeros::crossing_past`, row PF8460): a true point at each fixed parameter of the side.
    /// That does not prove it the only one on the plane across the curve, where the patch's
    /// parameter lines lean on the side. A side admitted by the coincidence margin alone
    /// (`Rules::rim_within`) has the distance proved, not that the crossing exists.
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
    /// `curve` holds as tightly everywhere, or where the branch claims no crossing bound
    /// ([`CurveBound::ToSurfaces`], PF3776).
    pub away: Option<Away>,
    /// Where a side was read through a net standing for its surface within a stated gap
    /// ([`intersect_read`](super::intersect_read), row PF2656): how far a crossing of the
    /// surfaces the reads stand for lies from the curve, piece by piece ([`Definitions`]).
    /// `curve` and `on_surface` stay the bounds against the reads, which the tracing's own
    /// bars judge. A piece with no such bound (a span proved by another bound, a node's or a
    /// corner's bracket, which holds of the reads only) has an infinite one. `None` where no
    /// gap was stated, or no piece has a bound.
    pub definitions: Option<Definitions>,
    /// The spans proved against the walls inside a crossing stretch's coincidence strip (row
    /// PF3006, ruling 12-12 "march into a crossing strip"): each span's two end points, in
    /// space, as the march placed them (points of the curve at its knots). Each such span lies
    /// within the coincidence of both surfaces over its whole length, enclosed, so a caller
    /// that re-traces a loose branch keeps them as traced and re-traces only the rest, its
    /// pieces ending at these points (ruling 12-12 "refit of a loose branch through a crossing
    /// strip", option (A)), with the span's proved bound in mm (its residuals on both
    /// surfaces, rounding included). Points, not parameters, so they hold through a reversal.
    /// `None` where the branch has no such span; empty where a step that remade its curve
    /// dropped them (the branch still runs through the strip: [`Branch::contact`]), and along a
    /// side standing for the section beside it ([`Self::stretch`]). A tube read at
    /// its nodes marks so the pieces its selected crossing goes on through (`tube.rs`, "Crossings
    /// of a pair so read"). In either case the mark says which curve goes on, not that the
    /// surfaces are proved to cross there.
    pub walls: Option<WallSpans>,
    /// Where the march's sampled arm took the branch's spans by the pin's span test (the
    /// decision site `MarchCert` under `Proofs::Sample`, rows PF3784, PF3824): what that test
    /// read of them. `curve` and `on_surface` are then what the spans are recorded within
    /// (their ends and inner samples with the sag between them, PF3824), which may pass what
    /// the pin's test read; a caller judging the branch loose reads this instead
    /// ([`Self::judged`], ruling 12-13 (A)), so the body is the one the pin builds. `None`
    /// where every span was proved, or the branch was built by another method: the bounds are
    /// what is judged.
    pub read: Option<Reading>,
    /// Whether the branch is a side of one surface along which the two cross, standing for the
    /// section beside it (a crossing stretch, row PF3006), and how far off it was asked for (row
    /// PF7452); `None` for any other branch. `curve` ([`CurveBound::ToSurfaces`], `walls` empty: no
    /// distance from the crossing is claimed) and `on_surface` are the side's own distance from the surfaces, proved over its whole length, and
    /// the curve is no solution of the two: where it stands past half the coincidence off one
    /// there is nothing nearer to re-trace it to, and up to the whole coincidence
    /// ([`SideReach::Whole`](super::SideReach::Whole)) it is on both.
    pub stretch: Option<super::SideReach>,
    /// The surfaces traced stood off the stored ones, and where the stored ones cross along this
    /// branch is not proved ([`Withheld::Displaced`]).
    pub displaced: bool,
    /// It meets a cut of a closed net whose two rows are apart ([`Withheld::Cut`], row PF9189).
    /// `curve` is then [`CurveBound::ToSurfaces`], and `walls` empty.
    pub at_cut: bool,
}

/// Why a branch the surfaces cross along claims its distance from both alone
/// ([`Branch::withheld`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Withheld {
    /// It runs through a crossing strip, a place within the coincidence of both surfaces whose
    /// spans are proved against the walls ([`Certificate::walls`], row PF3776).
    Strip,
    /// The surfaces were moved to be traced and stand off their stored places there, and beside a
    /// near tangency the crossing of the stored ones may lie any way off (row PF7605).
    Displaced,
    /// It meets the cut of a closed net whose first and last rows are apart, where the surface jumps
    /// (row PF9189). The curve runs on through the step, and on the plane across it there the
    /// surfaces may have no point in common.
    Cut,
}

/// What the pin's span test read of a branch whose spans the march's sampled arm took
/// ([`Certificate::read`], row PF3824): a reading, not a bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reading {
    /// The 3D curve's distance from the intersection, as read (with the rounding the
    /// certificate's bound carries).
    pub curve: Length,
    /// Each pcurve's residual on its surface, as read: the first surface's, then the second's.
    pub on_surface: [Length; 2],
}

impl Certificate {
    /// What a caller judges the branch's looseness by (ruling 12-13 (A), row PF3824): where
    /// the march's sampled arm took its spans ([`Self::read`]) and its recorded bounds stay
    /// within `zone`, what the pin's span test read of them (the 3D curve's from both
    /// surfaces, then each pcurve's), so the body is the one the pin builds; otherwise, the
    /// bounds themselves. A branch recorded past the zone is truly loose, whatever the pin's
    /// test read, and is judged by its bounds.
    #[must_use]
    pub fn judged(&self, zone: Length) -> (Length, [OnSurface; 2]) {
        let bounds = (self.curve.to_surfaces(), self.on_surface);
        let Some(r) = self.read else {
            return bounds;
        };
        let within_zone = bounds.0 <= zone
            && bounds.1.iter().all(|o| {
                matches!(o, OnSurface::Exact) || matches!(o, OnSurface::Within(w) if *w <= zone)
            });
        if within_zone {
            (r.curve, r.on_surface.map(OnSurface::Within))
        } else {
            bounds
        }
    }

    /// Whether this is a side the surfaces cross along ([`Self::stretch`]) on both within `zone`:
    /// the curve is then taken as it stands, however near `zone` it is.
    #[must_use]
    pub fn is_side_within(&self, zone: Length) -> bool {
        self.stretch == Some(super::SideReach::Whole)
            && self.curve.to_surfaces() <= zone
            && self.on_surface.iter().all(|o| match o {
                OnSurface::Exact => true,
                OnSurface::Within(w) => *w <= zone,
            })
    }

    /// The certificate for the operands the other way round: each side's claims swapped.
    #[must_use]
    pub fn turned(self) -> Self {
        let [a, b] = self.on_surface;
        Self {
            on_surface: [b, a],
            read: self.read.map(|r| {
                let [ra, rb] = r.on_surface;
                Reading {
                    curve: r.curve,
                    on_surface: [rb, ra],
                }
            }),
            ..self
        }
    }
}

/// The spans of [`Certificate::walls`]: each span's two end points and its proved bound, in mm.
pub type WallSpans = Arc<[([Point3; 2], f64)]>;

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

#[cfg(test)]
mod tests {
    use super::*;

    /// Row PF3824, ruling 12-13 (A): a branch whose spans the march's sampled arm took is
    /// judged by what the pin's test read while its recorded bounds stay within the zone, and
    /// by those bounds past it; a branch with no reading by its bounds; turning swaps the
    /// reading's sides with the bounds'.
    #[test]
    fn a_taken_branch_is_judged_by_its_reading_within_the_zone() {
        let mm = Length::from_mm;
        let cert = |curve: f64, on: [f64; 2], read: Option<Reading>| Certificate {
            curve: CurveBound::ToIntersection(mm(curve)),
            on_surface: on.map(|o| OnSurface::Within(mm(o))),
            away: None,
            definitions: None,
            walls: None,
            read,
            displaced: false,
            at_cut: false,
            stretch: None,
        };
        let read = Reading {
            curve: mm(4e-7),
            on_surface: [mm(1e-7), mm(2e-7)],
        };
        let zone = mm(1e-5);
        let read_back = (mm(4e-7), [mm(1e-7), mm(2e-7)].map(OnSurface::Within));
        assert_eq!(cert(6e-7, [3e-7, 2e-7], Some(read)).judged(zone), read_back);
        let past = cert(2e-5, [3e-7, 2e-7], Some(read));
        assert_eq!(
            past.judged(zone),
            (past.curve.to_surfaces(), past.on_surface)
        );
        let off = cert(6e-7, [3e-7, 2e-5], Some(read));
        assert_eq!(off.judged(zone), (off.curve.to_surfaces(), off.on_surface));
        let none = cert(6e-7, [3e-7, 2e-7], None);
        assert_eq!(
            none.judged(zone),
            (none.curve.to_surfaces(), none.on_surface)
        );
        let turned = cert(6e-7, [3e-7, 2e-7], Some(read)).turned();
        assert_eq!(
            turned.on_surface,
            [mm(2e-7), mm(3e-7)].map(OnSurface::Within)
        );
        assert_eq!(
            turned.read.map(|r| r.on_surface),
            Some([mm(2e-7), mm(1e-7)])
        );
    }

    /// A node's arm that was read is named beside the one debt the answer names, and once.
    #[test]
    fn a_read_arm_is_owed_beside_another_debt() {
        let node = |owed| Node {
            point: Point3::new(0.0, 0.0, 0.0),
            uv: [Point2::new(0.0, 0.0); 2],
            kind: NodeKind::Crossing,
            owed,
        };
        let read = Owed::NodeArmRead;
        for (owed, want) in [
            (None, vec![read]),
            (Some(read), vec![read]),
            (Some(Owed::ScxRetry), vec![Owed::ScxRetry, read]),
        ] {
            let t = Traced {
                nodes: vec![node(None), node(Some(read)), node(Some(read))],
                owed,
                ..Traced::default()
            };
            assert_eq!(t.debts().collect::<Vec<_>>(), want);
        }
    }

    /// Row PF7402: the doubt beside the tangent curves and what the tracing owes itself are both
    /// told, whichever kind comes first, and stay so with the operands turned.
    #[test]
    fn a_doubt_beside_the_curves_is_told_whatever_the_tracing_owes() {
        for own in [Owed::BoundaryCurve, Owed::InteriorStart, Owed::SampledNode] {
            let mut t = Traced {
                owed: Some(own),
                ..Traced::default()
            };
            assert!(t.debts().eq([own]));
            t.may_meet_beside();
            assert!(t.debts().eq([own, Owed::BesideTangent]), "{t:?}");
            assert_eq!(t.owed, Some(own));
            t.start_unheld = true;
            assert!(t.debts().eq([own, Owed::StartUnheld, Owed::BesideTangent]));
            t.by_fits = true;
            let (start, strip) = (Owed::StartUnheld, Owed::RimStripWidth);
            assert!(t.debts().eq([own, start, strip, Owed::BesideTangent]));
            assert!(t.turned().is_some_and(|t| t.beside));
        }
        let mut t = Traced::default();
        assert_eq!(t.debts().count(), 0);
        t.may_meet_beside();
        assert!(t.debts().eq([Owed::BesideTangent]));
        assert_eq!(t.owed, Some(Owed::BesideTangent));
    }
}
