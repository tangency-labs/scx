// Written for solidcorex. Apache-2.0.
//! [`Draft::order_fins`]: an edge's fins put in radial order, counter-clockwise about its
//! direction, as `finish`'s radial check (research 63 §6.15) reads them. One rule for every
//! operation that leaves an edge with more than two fins: the Boolean's pinches, the
//! stitch's joins onto an edge two faces already bound.
//!
//! Each face leaves the edge at its midpoint in the direction `d = σ N × T` (`T` the edge's
//! tangent, `N` the face's normal at the use's lift, `σ` the use's sense), and the fins are
//! sorted by the angle of `d`. Two faces leaving in one direction (tangent along the edge,
//! BO22, to within what the lift's distance from the edge can turn them) are ordered by
//! their bends: past the edge the one bending further counter-clockwise (its normal
//! curvature along `d`, with the use's sense) lies further counter-clockwise, in closed form
//! on the analytic kinds. Bends that tie are faces agreeing to second order across the
//! edge, which may meet inside a face as well: [`FinOrderError::Tied`].

use core::fmt;
use std::f64::consts::TAU;

use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_nurbs::Approach;

use super::Draft;
use crate::id::EdgeId;
use crate::record::{EdgeShape, Fin, UseGeom};

/// Two faces leaving an edge closer than this, in radians, leave it in one direction.
pub(crate) const TIED: f64 = 1e-9;

use crate::radial_tie::CURVATURE_SLACK;

/// Why [`Draft::order_fins`] left an edge's fins as they were.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FinOrderError {
    /// The edge is not live or has no curve, or a use of it has no pcurve: the caller's draft
    /// is not ready to order.
    Malformed {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve has no direction where the order is read: it stands still there (an
    /// empty span, all its control points one point), which a valid curve may.
    Still {
        /// The edge.
        edge: EdgeId,
    },
    /// Two faces leave the edge in one direction and bend alike past it, or a face has no
    /// normal or bend there: no order is proved.
    Tied {
        /// The edge.
        edge: EdgeId,
    },
}

impl FinOrderError {
    /// [`ErrorKind::Defect`] for a malformed draft, [`ErrorKind::Unsupported`] for a
    /// curve standing still or a tie.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Malformed { .. } => ErrorKind::Defect,
            Self::Still { .. } | Self::Tied { .. } => ErrorKind::Unsupported,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Malformed { .. } => "fin_order_malformed",
            Self::Still { .. } => "fin_order_still",
            Self::Tied { .. } => "fin_order_tied",
        }
    }
}

impl fmt::Display for FinOrderError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Malformed { edge } => {
                write!(
                    f,
                    "fin order: edge {edge} has no curve or pcurve to order by"
                )
            }
            Self::Still { edge } => {
                write!(
                    f,
                    "fin order: the curve of edge {edge} stands still where the order is read"
                )
            }
            Self::Tied { edge } => {
                write!(
                    f,
                    "fin order: two faces leave edge {edge} alike to second order"
                )
            }
        }
    }
}

impl core::error::Error for FinOrderError {}

/// One of several edges on one curve, as [`Draft::radial_order_across`] reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coincident {
    edge: EdgeId,
    at: f64,
    reversed: bool,
}

impl Coincident {
    /// `edge` read at its parameter `at`, running the way the first edge does.
    #[must_use]
    pub const fn new(edge: EdgeId, at: f64) -> Self {
        Self {
            edge,
            at,
            reversed: false,
        }
    }

    /// The same edge, running against the first when `reversed`.
    #[must_use]
    pub const fn against(mut self, reversed: bool) -> Self {
        self.reversed = reversed;
        self
    }
}

/// How a fin's face leaves the edge at its middle.
#[derive(Debug, Clone, Copy)]
struct Leaving {
    fin: Fin,
    /// The counter-clockwise angle of `d = σ N × T` from the first fin's.
    angle: f64,
    /// The face's bend toward the counter-clockwise side past `d`: its normal curvature
    /// along `d`, with the use's sense. Larger is further counter-clockwise.
    bend: f64,
    /// The face's largest principal curvature, which bounds how far `bend` can move.
    kmax: f64,
    /// The face's surface's [`scx_surface::Surface::quadric_tan`].
    quadric: Option<f64>,
}

/// A radial order read from a draft ([`Draft::radial_order`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RadialOrder {
    /// The fins, in order.
    pub fins: Vec<Fin>,
    /// The proof the order owes, where two of its faces are ordered by an estimate
    /// ([`crate::radial_tie::Lens::Estimated`]). A caller that decides by the order notes it on
    /// what it builds ([`Draft::rest_on`]).
    pub owed: Option<Owed>,
}

impl Draft {
    /// Puts the fins of `edge` in radial order (see the module), `zone` how far a lift may
    /// stand from the edge where the edge records no accuracy.
    ///
    /// # Errors
    ///
    /// [`FinOrderError`]; the fins are then left as they were.
    pub fn order_fins(&mut self, edge: EdgeId, zone: f64) -> Result<(), FinOrderError> {
        let order = self.radial_order(edge, zone)?;
        self.adjacency_mut(edge)
            .ok_or(FinOrderError::Malformed { edge })?
            .fins = order.fins;
        if let Some(owed) = order.owed {
            self.rest_on(owed);
        }
        Ok(())
    }

    /// Notes on the draft, and on the body it becomes ([`crate::Brep::noted`]), that it rests on
    /// evidence that owes `owed`, a kind with no site ([`Basis::Sampled`]): of the whole body, so
    /// no edge's record, which later operations read, is changed.
    pub fn rest_on(&mut self, owed: Owed) {
        self.t.note(Basis::Sampled { owed });
    }

    /// The fins of `edge` in radial order (see the module), read without moving them: what
    /// [`Draft::order_fins`] would put there, for a caller that reads the sectors about an
    /// edge before it builds.
    ///
    /// # Errors
    ///
    /// [`FinOrderError`], as [`Draft::order_fins`].
    pub fn radial_order(&self, edge: EdgeId, zone: f64) -> Result<RadialOrder, FinOrderError> {
        let e = self.edge(edge).ok_or(FinOrderError::Malformed { edge })?;
        let Some(EdgeShape::Curve { interval, .. }) = e.shape() else {
            return Err(FinOrderError::Malformed { edge });
        };
        let at = 0.5 * (interval.min() + interval.max());
        self.radial_order_across(&[Coincident::new(edge, at)], zone)
    }

    /// The radial order (see the module) the fins of `edges` would take as one edge, each read
    /// at its own parameter of one place along them, counter-clockwise about the first: what a
    /// caller about to join edges on one curve reads to know that an order is proved.
    ///
    /// # Errors
    ///
    /// [`FinOrderError`], as [`Draft::order_fins`], a tie named at the first edge.
    pub fn radial_order_across(
        &self,
        edges: &[Coincident],
        zone: f64,
    ) -> Result<RadialOrder, FinOrderError> {
        let Some(&Coincident { edge, .. }) = edges.first() else {
            return Ok(RadialOrder {
                fins: Vec::new(),
                owed: None,
            });
        };
        let malformed = || FinOrderError::Malformed { edge };
        let tied = || FinOrderError::Tied { edge };
        let mut rho = zone;
        let mut leaving: Vec<Leaving> = Vec::with_capacity(edges.len());
        let mut e1 = None;
        for c in edges {
            let malformed = || FinOrderError::Malformed { edge: c.edge };
            let e = self.edge(c.edge).ok_or_else(malformed)?;
            let Some(EdgeShape::Curve { curve, .. }) = e.shape() else {
                return Err(malformed());
            };
            rho = e.accuracy().map_or(rho, |r| r.acc.length().mm().max(rho));
            let along = if c.reversed { -1.0 } else { 1.0 };
            let tan = curve
                .tangent_dir(c.at, Approach::Above)
                .ok_or(FinOrderError::Still { edge: c.edge })?
                .as_vec()
                * along;
            for u in e.uses() {
                let u = u.ok_or_else(malformed)?;
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    return Err(malformed());
                };
                let uv = pc.point(c.at);
                let surface = u.face().surface();
                let sense = u.sense().sign() * along;
                let n = surface
                    .normal(uv, [Approach::Above; 2])
                    .ok_or_else(tied)?
                    .as_vec();
                let d = (n.cross(tan) * sense)
                    .normalized()
                    .ok_or_else(tied)?
                    .as_vec();
                let bend = surface
                    .normal_curvature(uv, [Approach::Above; 2], d)
                    .ok_or_else(tied)?;
                let e1 = *e1.get_or_insert(d);
                let a = fmath::atan2(d.dot(tan.cross(e1)), d.dot(e1));
                let angle = if a < 0.0 { a + TAU } else { a };
                leaving.push(Leaving {
                    fin: u.fin(),
                    angle,
                    bend: bend.along * sense,
                    kmax: bend.largest,
                    quadric: surface.quadric_tan(),
                });
            }
        }
        // Start past the widest gap, so no run of tied directions wraps round the start.
        leaving.sort_by(|x, y| x.angle.total_cmp(&y.angle));
        let n = leaving.len();
        let gap = |i: usize| -> f64 {
            let (Some(a), Some(b)) = (leaving.get(i), leaving.get((i + 1) % n)) else {
                return 0.0;
            };
            let g = b.angle - a.angle;
            if i + 1 == n { g + TAU } else { g }
        };
        let widest = (0..n)
            .max_by(|&i, &j| gap(i).total_cmp(&gap(j)))
            .ok_or_else(malformed)?;
        if gap(widest) <= TIED {
            return Err(tied());
        }
        leaving.rotate_left((widest + 1) % n);
        let base = leaving.first().map_or(0.0, |l| l.angle);
        for l in &mut leaving {
            let a = l.angle - base;
            l.angle = if a < 0.0 { a + TAU } else { a };
        }
        // Runs of tied directions, each ordered by bend.
        let mut order = Vec::with_capacity(n);
        let mut run: Vec<Leaving> = Vec::new();
        let mut owed = None;
        for (i, l) in leaving.iter().enumerate() {
            run.push(*l);
            // Moving the sample by `rho` turns each face's `d` by about its `kmax rho`, so
            // directions within the pair's spread, `2 kmax rho + TIED / 2` per fin
            // (scx-check's radial spread, one rule for both), leave in one direction at the
            // body's resolution: #9216's r 3.5 wall, its circle 2.6e-8 off the pinch,
            // leaves 7.4e-9 off the slit's plane (PF1670). Their bends order them wherever
            // it matters: where a direction gap `a` and a bend gap `b` disagree, the faces
            // stand at most `a^2 / 2b` apart, and with `a <= 2 (kx + ky) rho` and `b` past
            // the slack below that is within `rho`.
            // Directions further apart, among three or more fins, whose bends order them
            // against their directions and whose faces part by no more than `rho` between
            // their two crossings (a lens under the reach, [`crate::radial_tie`], PF3410) are
            // ordered by bend too: the one rule every radial reader calls.
            if let Some(m) = leaving.get(i + 1) {
                let gap = m.angle - l.angle;
                let spread = TIED + 2.0 * (l.kmax + m.kmax) * rho;
                let pair = [l, m].map(|v| crate::radial_tie::Leave {
                    bend: v.bend,
                    kmax: v.kmax,
                    quadric: v.quadric,
                });
                if gap <= spread {
                    // perf: one closed form a tied pair among three or more fins (PF6972)
                    if n > 2 {
                        let tie = crate::radial_tie::spread_tied(gap + spread, pair, rho);
                        owed = owed.or_else(|| tie.owed());
                    }
                    continue;
                }
                if n > 2
                    && m.bend < l.bend
                    && let Some(lens) = crate::radial_tie::lens_tied(gap + spread, pair, rho)
                {
                    owed = owed.or_else(|| lens.owed());
                    continue;
                }
            }
            run.sort_by(|x, y| x.bend.total_cmp(&y.bend));
            for w in run.windows(2) {
                if let [x, y] = w {
                    // Moving the sample by `rho` turns `d` by `kmax rho` and moves the bend
                    // by about twice `kmax^2 rho`; doubled again for the change of
                    // curvature along the surface, plus the curvatures' rounding.
                    let k = x.kmax.max(y.kmax).max(x.bend.abs()).max(y.bend.abs());
                    let slack =
                        4.0 * (x.kmax * x.kmax + y.kmax * y.kmax) * rho + CURVATURE_SLACK * k;
                    if y.bend - x.bend <= slack {
                        return Err(tied());
                    }
                }
            }
            order.extend(run.drain(..).map(|l| l.fin));
        }
        Ok(RadialOrder { fins: order, owed })
    }
}

impl crate::Located for FinOrderError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Malformed { edge } | Self::Still { edge } | Self::Tied { edge } => edge.loci(),
        }
    }
}
