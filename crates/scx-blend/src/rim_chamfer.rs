// Written for solidcorex. Apache-2.0.
//! Constant-radius fillets and equal-distance chamfers of planar end loops on spline walls.
//!
//! The replacement surface is a periodic NURBS. It has no analytic
//! blend record. Return a checked body and its actual edit history instead
//! of claiming one of the rolling sections described by `MadeBlend`.

use self::wire::{Bounds, Plan};
use crate::insert::{NoItems, reported};
use scx_algo::executor::Executor;
use scx_base::error::ErrorKind;
use scx_brep::{
    Brep, EdgeId,
    op::{Cx, Done},
};
use scx_num::{
    budget::{Budget, Exhausted, Stop},
    units::Length,
};
use scx_nurbs_surface::ParamAxis::U;
use std::collections::BTreeSet;
mod sew;
#[cfg(test)]
mod tests;
mod wire;

/// Why a complete end loop could not be chamfered or rounded.
#[derive(Debug)]
#[non_exhaustive]
pub enum RimChamferError {
    /// The stock and context have different resolutions.
    OtherDocument,
    /// A complete, disjoint chain and a resolved width per end are required.
    InvalidSelection,
    /// No change from the last successful operation.
    Unchanged,
    /// A stage could not establish its geometric preconditions.
    Unsupported(String),
    /// The final body did not pass the full proof.
    Unproved(Box<scx_check::Findings>),
    /// The full check could not run to completion.
    Check(scx_check::CheckError),
    /// The operation spent the context's budget.
    Exhausted(Exhausted),
    /// The caller stopped the operation.
    Cancelled,
}
impl RimChamferError {
    /// The action the caller can take.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::OtherDocument | Self::InvalidSelection | Self::Unchanged => ErrorKind::Refused,
            Self::Unproved(f) if f.ran_short() => ErrorKind::Exhausted,
            Self::Unsupported(_) | Self::Unproved(_) => ErrorKind::Unsupported,
            Self::Check(e) => e.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }
}
impl std::fmt::Display for RimChamferError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::OtherDocument => f.write_str("different document resolution"),
            Self::InvalidSelection => {
                f.write_str("select disjoint complete rims and one resolved width per rim")
            }
            Self::Unchanged => f.write_str("unchanged widths"),
            Self::Unsupported(why) => f.write_str(why),
            Self::Unproved(_) => f.write_str("unproved rim blend"),
            Self::Check(e) => e.fmt(f),
            Self::Exhausted(e) => e.fmt(f),
            Self::Cancelled => f.write_str("rim blend stopped"),
        }
    }
}
impl std::error::Error for RimChamferError {}
impl scx_brep::Located for RimChamferError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unproved(f) => f.list.iter().flat_map(scx_brep::Located::loci).collect(),
            _ => Vec::new(),
        }
    }
}

/// A prepared set of complete end loops. The original, untrimmed supports
/// are fixed. A later successful edit of the same rims keeps its topology.
/// Start again from a new stock after any other edit.
pub struct RimChamfer {
    stock: Brep,
    plans: Vec<Plan>,
    current: Option<(Brep, Vec<Rim>)>,
}
#[derive(Clone)]
struct Rim {
    size: f64,
    layout: sew::Layout,
}

type Error = RimChamferError;

/// Fillets and chamfers share the same preparation and proof errors.
pub type RimFilletError = RimChamferError;

/// A constant-radius circular round on complete planar end loops of
/// spline walls. The two support surfaces and their trim axes stay
/// fixed. Every accepted update is a new body with its own history.
pub struct RimFillet(RimChamfer);

#[derive(Clone, Copy, PartialEq, Eq)]
enum Shape {
    Chamfer,
    Round,
}

impl RimFillet {
    /// Prepare one or two entire, disjoint rims, with the same input
    /// requirements as [`RimChamfer::new`]. Only convex rims on solids
    /// with a regular inward rolling branch on the first wall span
    /// and a single turn about the cap axis are supported.
    pub fn new(stock: &Brep, rims: &[Vec<EdgeId>], cx: &mut Cx<'_>) -> Result<Self, Error> {
        RimChamfer::new(stock, rims, cx).map(Self)
    }

    /// The stock before the first success, then the last accepted body.
    pub fn current(&self) -> &Brep {
        self.0.current()
    }

    /// Round each loop to its own radius in selection order.
    /// The returned changes are relative to [`Self::current`] before
    /// this call. Failure leaves the previous body and IDs intact.
    /// Requires proof mode, including a full check of the sealed body.
    pub fn apply(
        &mut self,
        radii: &[Length],
        executor: &dyn Executor,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Error> {
        self.0.run(radii, Shape::Round, true, executor, cx)
    }

    // Only the gesture may publish this result, after its full check.
    pub(crate) fn build_from_stock(
        &mut self,
        radii: &[Length],
        executor: &dyn Executor,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Error> {
        self.0.run(radii, Shape::Round, false, executor, cx)
    }
}

fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Error> {
    stop.check().map_err(|_| Error::Cancelled)?;
    budget
        .charge(u64::try_from(n).unwrap_or(u64::MAX))
        .map_err(Error::Exhausted)
}

// The checker accounts for its own nested work. Account for the remaining
// rim reads, certified packets and assembled sections only once, including
// the case where the caller abandons an unsupported construction.
fn charged<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<T, Error>,
) -> Result<T, Error> {
    cx.own_budget(|budget, cx| {
        let before = cx.scratch.charged();
        let result = f(budget, cx);
        let nested = cx.scratch.charged().saturating_sub(before);
        cx.scratch
            .note_charged(budget.used().saturating_sub(nested));
        result
    })
}
impl RimChamfer {
    /// Prepare one or two entire, disjoint planar rims on a common NURBS
    /// wall per rim. The input is a valid body. Each cap has one simple,
    /// forward loop of at least two edges. Each wall panel has four sides
    /// and is bounded across the rim by isoparametric seams. The end
    /// station and the wall's first knot interval must contain the cut.
    ///
    /// The solver supports degrees one to four and verifies the rim
    /// against actual NURBS, circular or elliptic boundary curves.
    pub fn new(stock: &Brep, rims: &[Vec<EdgeId>], cx: &mut Cx<'_>) -> Result<Self, Error> {
        if stock.resolution() != cx.doc.resolution() {
            return Err(Error::OtherDocument);
        }
        if rims.is_empty() || rims.len() > 2 {
            return Err(Error::InvalidSelection);
        }
        charged(cx, |budget, cx| {
            let mut seen = BTreeSet::new();
            let mut plans = Vec::new();
            for rim in rims {
                pay(rim.len(), budget, cx.stop)?;
                if rim.len() < 2 || !rim.iter().all(|e| seen.insert(*e)) {
                    return Err(Error::InvalidSelection);
                }
                // Charge the whole control net before remapping its axes.
                let net_size = rim
                    .first()
                    .and_then(|&id| stock.edge(id))
                    .and_then(|e| {
                        e.uses().find_map(|u| match u.face().surface() {
                            scx_surface::Surface::Nurbs(w) => Some(w.points().points().len()),
                            _ => None,
                        })
                    })
                    .ok_or_else(|| Error::Unsupported("missing spline wall".into()))?;
                pay(net_size, budget, cx.stop)?;
                let plan = Plan::new(stock, rim).map_err(Error::Unsupported)?;
                pay(plan.cells(), budget, cx.stop)?;
                if plan.ordered.len() != rim.len()
                    || plan.starts.len() != rim.len()
                    || !plan.starts.windows(2).all(|a| matches!(a,[u,v] if u<v))
                    || plan
                        .starts
                        .last()
                        .is_none_or(|&t| !t.is_finite() || t >= 1.)
                {
                    return Err(Error::Unsupported("incomplete parameter coverage".into()));
                }
                plans.push(plan);
            }
            Ok(Self {
                stock: stock.clone(),
                plans,
                current: None,
            })
        })
    }

    /// The stock before the first success, then the last accepted body.
    pub fn current(&self) -> &Brep {
        self.current.as_ref().map_or(&self.stock, |x| &x.0)
    }

    /// Set one distance per selected loop, in the order passed to
    /// [`Self::new`]. Both supports are measured in each normal section,
    /// with arc length on the curved side. The caller supplies the
    /// executor for the independent certified sections.
    ///
    /// Returns changes from [`Self::current`] before this call. A refusal,
    /// failed proof or interruption leaves that body and its IDs intact.
    /// Requires proof mode, including a full check of the sealed body.
    pub fn apply(
        &mut self,
        widths: &[Length],
        executor: &dyn Executor,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Error> {
        self.run(widths, Shape::Chamfer, true, executor, cx)
    }

    // Only the gesture may publish this result, after its full check.
    pub(crate) fn build_from_stock(
        &mut self,
        widths: &[Length],
        executor: &dyn Executor,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Error> {
        self.run(widths, Shape::Chamfer, false, executor, cx)
    }

    fn run(
        &mut self,
        widths: &[Length],
        shape: Shape,
        commit: bool,
        executor: &dyn Executor,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Error> {
        if self.stock.resolution() != cx.doc.resolution() {
            return Err(Error::OtherDocument);
        }
        if !cx.proves() {
            return Err(Error::Unsupported("proof mode required".into()));
        }
        let zone = self.stock.resolution().zone().mm();
        if widths.len() != self.plans.len() || !widths.iter().all(|&x| resolved(x, zone)) {
            return Err(Error::InvalidSelection);
        }
        charged(cx, |budget, cx| {
            pay(widths.len(), budget, cx.stop)?;
            let previous = self
                .current
                .as_ref()
                .filter(|_| commit)
                .map(|(_, rims)| rims);
            let mut work = Vec::new();
            for (i, (plan, width)) in self.plans.iter().zip(widths).enumerate() {
                let old = previous.and_then(|v| v.get(i));
                let size = width.mm();
                if old.is_none_or(|p| p.size != size) {
                    work.push((old.is_some_and(|p| p.size < size), i, plan, size, old));
                }
            }
            if work.is_empty() {
                return Err(Error::Unchanged);
            }
            // Shorten first. Both end trims can share a longitudinal edge.
            work.sort_by_key(|x| x.0);
            let mut rims: Vec<_> = (0..widths.len())
                .map(|i| previous.and_then(|v| v.get(i)).cloned())
                .collect();
            let mut draft = if commit { self.current() } else { &self.stock }.edit();
            for (_, i, plan, size, old) in work {
                let rails = if shape == Shape::Round {
                    let ask = crate::BlendAsk {
                        edges: plan.ordered.clone(),
                        size: crate::Size::Radius(Length::from_mm(size)),
                        section: scx_surface::blend::Section::Circle,
                    };
                    match crate::too_small::rounds_too_small(&self.stock, &[ask], budget, cx.stop) {
                        Ok(None) => {}
                        Err(crate::InsertError::Exhausted(x)) => return Err(Error::Exhausted(x)),
                        Err(crate::InsertError::Stopped) => return Err(Error::Cancelled),
                        _ => return Err(Error::InvalidSelection),
                    }
                    let limit = self.stock.resolution().net_goal().mm().min(1e-6);
                    let packets = plan.round_packets().map_err(Error::Unsupported)?;
                    pay(packets.len(), budget, cx.stop)?;
                    match plan.round(size, &packets, limit, executor, cx.stop, true) {
                        Ok(Some(rails)) => Ok(rails),
                        Err(msg) => Err(msg),
                        Ok(None) => {
                            // A contact proof may need narrower spans. Refit once,
                            // charging the whole second pass before dispatch.
                            pay(packets.len().saturating_mul(2), budget, cx.stop)?;
                            let fine: Vec<_> = packets
                                .into_iter()
                                .flat_map(|(i, a, b)| {
                                    let m = a.midpoint(b);
                                    [(i, a, m), (i, m, b)]
                                })
                                .collect();
                            if !fine.iter().all(|(_, a, b)| a < b) {
                                return Err(Error::Unsupported("unresolved round span".into()));
                            }
                            plan.round(size, &fine, limit, executor, cx.stop, false)
                                .and_then(|v| v.ok_or_else(|| "unproved round".into()))
                        }
                    }
                } else {
                    let packets = plan.prepare_packets(size).map_err(Error::Unsupported)?;
                    pay(packets.len(), budget, cx.stop)?;
                    plan.apply(size, &packets, executor, cx.stop)
                };
                pay(0, budget, cx.stop)?;
                let r: Rails = rails.map_err(Error::Unsupported)?.into();
                pay(r.bounds.segments, budget, cx.stop)?;
                if !r.bounds.clean(self.stock.resolution().zone().mm()) {
                    return Err(Error::Unsupported("unproved rail".into()));
                }
                let order: Vec<_> = r
                    .ordered
                    .iter()
                    .copied()
                    .zip(r.starts.iter().copied())
                    .collect();
                let layout = sew::insert(
                    &self.stock,
                    &mut draft,
                    &order,
                    1.,
                    &r,
                    old.map(|s| &s.layout),
                )
                .map_err(Error::Unsupported)?;
                *rims.get_mut(i).ok_or(Error::InvalidSelection)? = Some(Rim { size, layout });
            }
            let rims = rims
                .into_iter()
                .collect::<Option<Vec<_>>>()
                .ok_or(Error::InvalidSelection)?;
            let (body, changes) = draft
                .finish(cx.doc)
                .map_err(|e| Error::Unsupported(format!("{:?}", e.cause)))?;
            if !commit {
                pay(0, budget, cx.stop)?;
                let report = reported(&body, budget.used());
                return Ok(Done::new(body, changes, report));
            }
            let found = cx
                .metered(budget, |cx| {
                    scx_check::check(&body, cx, scx_check::Scope::Full)
                })
                .map_err(Error::Check)?;
            if !found.is_proved() || found.ran_short() {
                return Err(Error::Unproved(Box::new(found)));
            }
            pay(0, budget, cx.stop)?;
            let report = reported(&body, budget.used());
            let done = Done::new(body, changes, report);
            self.current = Some((done.body.clone(), rims));
            Ok(done)
        })
    }
}

use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::NurbsSurface;
use std::sync::Arc;

struct Rail {
    space: Arc<NurbsCurve<3>>,
    support: Arc<NurbsCurve<2>>,
}
struct Rails {
    wall: Rail,
    plane: Rail,
    net: Arc<NurbsSurface<3>>,
    bounds: Bounds,
    ordered: Vec<EdgeId>,
    starts: Vec<f64>,
}
impl From<wire::Rail> for Rail {
    fn from(r: wire::Rail) -> Self {
        Self {
            space: Arc::new(r.space),
            support: Arc::new(r.support),
        }
    }
}
impl From<wire::Rails> for Rails {
    fn from(r: wire::Rails) -> Self {
        Self {
            wall: r.wall.into(),
            plane: r.plane.into(),
            net: Arc::new(r.net),
            ordered: r.ordered,
            starts: r.starts,
            bounds: r.bounds,
        }
    }
}

// Equal distances are the two setbacks of a chord section. Use the same
// resolution test as the ordinary trace, even on a prepared edit.
fn resolved(width: Length, zone: f64) -> bool {
    width.mm().is_finite()
        && crate::too_small::setback_below_resolution([width.mm(); 2], zone).is_none()
}
