// Written for solidcorex. Apache-2.0.
//! [`continuity`]: the order of contact the two faces across an edge are proved to have,
//! kept apart from the drops measured across it (research 74 §25).

use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::along::{Claim, Edge, Faces, Proof, Side, angle_claim, tolerance};
use crate::error::BodyqError;

/// An order of contact across an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Order {
    /// The faces meet: no gap.
    G0,
    /// Their normals agree.
    G1,
    /// Their normal sections' curvatures across the edge agree.
    G2,
    /// So do those curvatures' rates along the section.
    G3,
    /// And the rates' rates.
    G4,
}

impl Order {
    /// The orders, lowest first.
    pub const ALL: [Self; 5] = [Self::G0, Self::G1, Self::G2, Self::G3, Self::G4];
}

/// How far apart the faces may be at each order and still count as continuous there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContinuityTolerances {
    /// G0: the distance between the faces' feet of a point of the edge.
    pub gap: Length,
    /// G1: the angle between the normals, radians, below pi.
    pub angle: f64,
    /// G2: the jump in normal-section curvature, per mm.
    pub curvature: f64,
    /// G3: the jump in its arc-length rate, per mm^2.
    pub curvature_rate: f64,
    /// G4: the jump in that rate's rate, per mm^3.
    pub curvature_accel: f64,
}

/// A drop measured across the edge at one parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measured {
    /// The edge curve's parameter.
    pub at: f64,
    /// The drop's bracket there, whole if unread. For sampled rates this is the
    /// point estimate, without a certified enclosure (see [`Continuity::sampled`]).
    pub bracket: Ivl,
}

/// Why the check stopped below G4.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Limit {
    /// The order fails: at `at` the drop is above its tolerance, certified (past G2 across
    /// a face read through its use, sampled: [`Continuity::sampled`]).
    Refuted {
        /// The order that fails.
        order: Order,
        /// The witness parameter.
        at: f64,
        /// The drop's bracket there.
        drop: Ivl,
    },
    /// The order could be neither proved nor refuted: at `at` the bracket straddles its
    /// tolerance. Past G2 across a face read through its use (a NURBS face, a blend) where
    /// no station could be read: `at` the edge's start and `drop` whole.
    Undecided {
        /// The order left open.
        order: Order,
        /// The parameter where it could not be told.
        at: f64,
        /// The drop's bracket there.
        drop: Ivl,
    },
}

/// The order met, whole-edge bounds and station measurements of an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Continuity {
    /// The highest order met in turn from G0, or `None` if G0 was not met. When
    /// [`Self::sampled`] is set, G3 and G4 here are station results only.
    pub proved: Option<Order>,
    /// What stopped the check at the next order. `None` when G4 was met.
    pub limit: Option<Limit>,
    /// At each order (G0 to G4), the largest drop among stations spread evenly over the
    /// edge, ends included: a measure, not a proof (a drop between stations may be larger).
    pub measured: [Measured; 5],
    /// At each order (G0 to G4), an upper bound on the drop over the entire
    /// trimmed edge, in the same units as [`Self::measured`]. Only a successful
    /// whole-edge proof supplies a bound. Sampled, failed, undecided and untested
    /// orders have `None`, even when the measured drop is zero.
    pub upper_bounds: [Option<f64>; 5],
    /// `Some(Owed::SeamRatesSampled)` where a face is read through its use (a NURBS face, a
    /// blend): G3 and G4 are then judged, and their drops read, by sampling at the stations
    /// (the pin's `continuity::station`), not proved; a G3 or G4 in `proved` or `limit` is
    /// the samples' answer. `None` where every order is proved or refuted.
    pub sampled: Option<Owed>,
}

/// The drops across an edge at one station ([`seam_stations`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// The edge curve's parameter.
    pub at: f64,
    /// The edge curve's point there.
    pub point: Point3,
    /// At each order (G0 to G4), the drop's certified bracket there: whole where it has none
    /// (no normal). Past G2 across a face read through its use (a NURBS face, a blend), a
    /// sampled point ([`Station::sampled`]).
    pub drops: [Ivl; 5],
    /// `Some(Owed::SeamRatesSampled)` where the G3 and G4 drops are samples, as
    /// [`Continuity::sampled`].
    pub sampled: Option<Owed>,
}

/// The stations the drops are measured at.
const STATIONS: usize = 9;

/// The order of contact across `edge`, and the drops measured there.
///
/// The orders are checked in turn, G0 to G4, along the whole edge where supported
/// (see the exception for rates below). The first order not met is the `limit`:
/// refuted with a witness, or undecided. One `budget` covers every order and every
/// station. All drops are measured at [`STATIONS`] parameters regardless of the limit,
/// so a G1 edge still reports its curvature jump.
///
/// The drops: G0 the distance between the two faces' feet of the curve's point; G1 the
/// angle between their oriented normals; G2 to G4 the jumps in the curvature of the normal
/// section across the edge (the plane of the normal and the direction square to the curve),
/// in its arc-length rate, and in that rate's rate, each read from the face's implicit
/// equation at its foot. A seam (one analytic surface on both sides, oriented alike) is G4
/// with zero drops.
///
/// A face with no closed-form field (a NURBS face, a blend on its placed net, a drafted wall
/// on its own definition) is read through the edge's use on it: its point and normal along the
/// pcurve, and its normal section's curvature across from the net's second partials (the
/// pin's `g2_within`). G0 to G2 are proved as for the others. The rates (G3, G4) have no
/// proof on a net yet (row PF4643): in every mode they are sampled, as the pin's SolidCraft
/// `continuity::station` reads them, from each side's partials to order four at the
/// stations, the order met where the largest jump among them is within its tolerance (the
/// pin's `highest_met`); the result is marked [`Continuity::sampled`].
///
/// # Errors
///
/// As [`tangent_all_along`](crate::tangent_all_along), with any tolerance not finite or
/// negative refused.
pub fn continuity(
    body: &Brep,
    edge: EdgeId,
    tol: &ContinuityTolerances,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Continuity, BodyqError> {
    let claims = claims_of(tol)?;
    let e = Edge::metered(body, edge, budget, stop)?;
    along(&e, &claims, budget, stop)
}

/// The drops across `edge` at `count` stations spread evenly over it, ends included: each
/// station's parameter, point and five drops (G0 to G4), read as [`continuity`] reads its
/// measured drops, which are the largest of these at nine stations. A measure, not a proof:
/// a drop between stations may be larger. A seam (one analytic surface on both sides,
/// oriented alike) has zero drops. One station is the edge's start, none an empty list (the
/// pin's `continuity_along`, whose stations that say nothing scx keeps, with whole drops).
/// One `budget` unit per drop read, one a station along a seam, and beside a face read through its
/// use what is walked before the first, as [`crease_turns`](crate::crease_turns) says.
///
/// # Errors
///
/// As [`continuity`].
pub fn seam_stations(
    body: &Brep,
    edge: EdgeId,
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Station>, BodyqError> {
    let e = Edge::metered(body, edge, budget, stop)?;
    // grown as the stations are read: `count` is the caller's, and may be more than can be held
    let mut out = Vec::new();
    let sampled = sampled_of(&e);
    if let Faces::Same = e.faces {
        stop.check()?;
        budget.charge(count as u64)?;
    }
    stations(&e, &drop_claims(), count, budget, stop, |at, drops| {
        out.push(Station {
            at,
            point: e.curve.point(at),
            drops,
            sampled,
        });
    })?;
    Ok(out)
}

/// The five claims read for their drops only: a drop does not depend on the tolerance.
const fn drop_claims() -> [Claim; 5] {
    let zero = Ivl::new(0.0, 0.0);
    [
        Claim::Gap(zero),
        Claim::Angle(zero, zero),
        Claim::Bend(0, 0.0),
        Claim::Bend(1, 0.0),
        Claim::Bend(2, 0.0),
    ]
}

/// The mark of `e`'s rates: sampled where a face is read through its use.
const fn sampled_of(e: &Edge<'_>) -> Option<Owed> {
    match e.faces {
        Faces::Uses { .. } => Some(Owed::SeamRatesSampled),
        Faces::Same | Faces::Two(_) => None,
    }
}

/// The parameter of station `i` of `count` spread evenly over `e`, ends included (one: its
/// start).
fn station_at(e: &Edge<'_>, i: usize, count: usize) -> f64 {
    let w = i as f64 / count.saturating_sub(1).max(1) as f64;
    if i > 0 && i + 1 == count {
        e.hi
    } else {
        e.lo + (e.hi - e.lo) * w
    }
}

/// Each of `count` stations spread evenly over `e`, ends included (one: its start), with the
/// drops of `claims` there, in order, to `visit` with the station's parameter: zero on a
/// seam; for a claim not proved through a use ([`Claim::reads_uses`]), its sampled jump
/// ([`Claim::rate_jump_at_uses`]), whole where a side cannot be read. One `budget` unit per
/// drop read.
fn stations<const N: usize>(
    e: &Edge<'_>,
    claims: &[Claim; N],
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
    mut visit: impl FnMut(f64, [Ivl; N]),
) -> Result<(), BodyqError> {
    for i in 0..count {
        let at = station_at(e, i, count);
        let mut drops = [Ivl::whole(); N];
        for (slot, claim) in drops.iter_mut().zip(claims.iter().copied()) {
            *slot = match &e.faces {
                Faces::Same => {
                    stop.check()?;
                    Ivl::from(0.0)
                }
                Faces::Uses { sides, .. } if !claim.reads_uses() => {
                    stop.check()?;
                    budget.charge(1)?;
                    claim
                        .rate_jump_at_uses(e, sides, at)
                        .map_or(Ivl::whole(), Ivl::from)
                }
                Faces::Two(f) => {
                    stop.check()?;
                    budget.charge(1)?;
                    claim.drop_at(e, f, at)
                }
                Faces::Uses { sides, .. } => {
                    stop.check()?;
                    budget.charge(1)?;
                    claim.drop_at_uses(e, sides, at)
                }
            };
        }
        visit(at, drops);
    }
    Ok(())
}

/// The five claims, G0 to G4, at `tol`.
pub(crate) fn claims_of(tol: &ContinuityTolerances) -> Result<[Claim; 5], BodyqError> {
    let gap = tolerance(tol.gap.mm())?;
    Ok([
        Claim::Gap(Ivl::from(gap) * Ivl::from(gap)),
        angle_claim(tol.angle)?,
        Claim::Bend(0, tolerance(tol.curvature)?),
        Claim::Bend(1, tolerance(tol.curvature_rate)?),
        Claim::Bend(2, tolerance(tol.curvature_accel)?),
    ])
}

/// [`continuity`] of an edge already read (a sheet seam's too): the proof and the drops.
pub(crate) fn along(
    e: &Edge<'_>,
    claims: &[Claim; 5],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Continuity, BodyqError> {
    if let Faces::Same = e.faces {
        let none = Measured {
            at: e.lo,
            bracket: Ivl::from(0.0),
        };
        return Ok(Continuity {
            proved: Some(Order::G4),
            limit: None,
            measured: [none; 5],
            upper_bounds: [Some(0.0); 5],
            sampled: None,
        });
    }
    let unread = Measured {
        at: e.lo,
        bracket: Ivl::whole(),
    };
    let verdict = prove(e, claims, budget, stop)?;
    // the largest drop at each order over the stations, the first where several are as large
    let mut measured = [unread; 5];
    let mut first = true;
    stations(e, claims, STATIONS, budget, stop, |at, drops| {
        for (slot, bracket) in measured.iter_mut().zip(drops) {
            if first || bracket.hi > slot.bracket.hi {
                *slot = Measured { at, bracket };
            }
        }
        first = false;
    })?;
    Ok(Continuity {
        proved: verdict.proved,
        limit: verdict.limit,
        measured,
        upper_bounds: verdict.upper_bounds,
        sampled: sampled_of(e),
    })
}

#[derive(Default)]
struct Verdict {
    proved: Option<Order>,
    limit: Option<Limit>,
    upper_bounds: [Option<f64>; 5],
}

/// Check each order up to the first limit. A sampled rate can pass without
/// contributing a range to the whole-edge bounds.
fn prove(
    e: &Edge<'_>,
    claims: &[Claim],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, BodyqError> {
    let mut verdict = Verdict::default();
    let orders = Order::ALL.into_iter().zip(&mut verdict.upper_bounds);
    for ((order, bound), &claim) in orders.zip(claims) {
        let proof = match &e.faces {
            Faces::Same => Proof::Holds(Ivl::from(0.0)),
            Faces::Two(f) => claim.along(e, f, budget, stop)?,
            Faces::Uses { sides, .. } if !claim.reads_uses() => {
                verdict.limit = sampled_rate(e, sides, order, claim, budget, stop)?;
                if verdict.limit.is_some() {
                    break;
                }
                verdict.proved = Some(order);
                continue;
            }
            Faces::Uses { sides, net } => claim.along_uses(e, sides, *net, budget, stop)?,
        };
        match proof {
            Proof::Holds(range) => {
                *bound = Some(range.hi);
                verdict.proved = Some(order);
            }
            Proof::Fails(at, drop) => {
                verdict.limit = Some(Limit::Refuted { order, at, drop });
                break;
            }
            Proof::Open(at, drop) => {
                verdict.limit = Some(Limit::Undecided { order, at, drop });
                break;
            }
        }
    }
    Ok(verdict)
}

/// The Sample arm of a rate (G3, G4) across faces read through their uses (row PF4603,
/// `Owed::SeamRatesSampled`; no Prove arm yet, row PF4643, so it runs in every mode): the
/// jump at each of [`STATIONS`] stations ([`Claim::rate_jump_at_uses`]), and the claim held
/// where the largest is within its tolerance, else failed there: the pin's SolidCraft
/// `continuity::station` and `highest_met`. Open at the edge's start with a whole drop where
/// no station reads. One `budget` unit per station.
fn sampled_rate(
    e: &Edge<'_>,
    sides: &[Side<'_>; 2],
    order: Order,
    claim: Claim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Limit>, BodyqError> {
    let unread = Limit::Undecided {
        order,
        at: e.lo,
        drop: Ivl::whole(),
    };
    let Claim::Bend(_, tol) = claim else {
        return Ok(Some(unread));
    };
    let mut worst: Option<(f64, f64)> = None;
    for i in 0..STATIONS {
        stop.check()?;
        budget.charge(1)?;
        let at = station_at(e, i, STATIONS);
        if let Some(jump) = claim.rate_jump_at_uses(e, sides, at)
            && worst.is_none_or(|(_, w)| jump > w)
        {
            worst = Some((at, jump));
        }
    }
    Ok(match worst {
        None => Some(unread),
        Some((_, jump)) if jump <= tol => None,
        Some((at, jump)) => Some(Limit::Refuted {
            order,
            at,
            drop: Ivl::from(jump),
        }),
    })
}

/// How far apart the faces across an edge may be and still join ([`join`]): G0 to G2 only.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JoinTolerances {
    /// G0: the distance between the faces' feet of a point of the edge.
    pub gap: Length,
    /// G1: the angle between the normals, radians, below pi.
    pub angle: f64,
    /// G2: the jump in normal-section curvature, per mm.
    pub curvature: f64,
}

/// How the faces across an edge join, as [`join`] proves it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Join {
    /// G1 is refuted at a station: the normals' certified angle there is above the
    /// tolerance. Nothing else is read: G0 is neither proved nor refuted, so an edge whose
    /// faces are also apart (a gap) reports `Crease` too.
    Crease {
        /// The station's parameter on the edge curve.
        at: f64,
        /// The angle's certified bracket there, wholly above the tolerance.
        angle: Ivl,
    },
    /// No station refutes G1: G0, G1 and G2 proved in turn, as [`continuity`] proves them.
    Read {
        /// The highest order proved all along the edge, at most G2; `None` when not even G0
        /// is.
        proved: Option<Order>,
        /// What stopped the proof below G2; `None` exactly when G2 is proved.
        limit: Option<Limit>,
        /// The station whose certified angle between the normals has the largest lower
        /// bound: the normals are at least that far apart there.
        angle: Measured,
    },
}

impl Join {
    /// The faces meet with one tangent plane all along the edge: G1 proved.
    #[must_use]
    pub fn tangent(&self) -> bool {
        matches!(self, Self::Read { proved: Some(o), .. } if *o >= Order::G1)
    }

    /// The faces meet with one tangent plane and one curvature across: G2 proved.
    #[must_use]
    pub fn smooth(&self) -> bool {
        matches!(self, Self::Read { proved: Some(o), .. } if *o >= Order::G2)
    }

    /// The faces meet at an angle somewhere, certified: G1 refuted (at a station or by the
    /// proof), or a station's angle bracket wholly above `least`, however small. Every
    /// answer `true` has a witness parameter where the normals are certified apart.
    ///
    /// The station witness is the station with the largest certified lower bound, not
    /// [`Continuity::measured`]'s angle, which is the station with the largest upper bound:
    /// a wide bracket there could hide a certified angle at another station.
    #[must_use]
    pub fn crease(&self, least: f64) -> bool {
        match self {
            Self::Crease { .. } => true,
            Self::Read { limit, angle, .. } => {
                matches!(
                    limit,
                    Some(Limit::Refuted {
                        order: Order::G1,
                        ..
                    })
                ) || angle.bracket.lo > least
            }
        }
    }
}

/// How the faces across `edge` join, refutation first: the normals' angle is read at the
/// stations [`continuity`] measures; where one is certified above `tol.angle`, G1 is refuted
/// and nothing else is read ([`Join::Crease`]). Otherwise G0 to G2 are proved in turn as
/// [`continuity`] proves them ([`Join::Read`]); the rates past G2 are never read.
///
/// One `budget` unit per station read, and the proofs' charges as [`continuity`]'s. Answers
/// are exact: a refutation has a certified witness, a proof covers the whole edge.
///
/// # Errors
///
/// As [`continuity`].
pub fn join(
    body: &Brep,
    edge: EdgeId,
    tol: &JoinTolerances,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Join, BodyqError> {
    let angle = angle_claim(tol.angle)?;
    let gap = Ivl::from(tolerance(tol.gap.mm())?);
    let claims = [
        Claim::Gap(gap * gap),
        angle,
        Claim::Bend(0, tolerance(tol.curvature)?),
    ];
    let e = Edge::metered(body, edge, budget, stop)?;
    let mut widest: Option<Measured> = None;
    stations(&e, &[angle], STATIONS, budget, stop, |at, [bracket]| {
        if widest.is_none_or(|w| bracket.lo > w.bracket.lo) {
            widest = Some(Measured { at, bracket });
        }
    })?;
    let widest = widest.unwrap_or(Measured {
        at: e.lo,
        bracket: Ivl::whole(),
    });
    if widest.bracket.lo > tol.angle {
        return Ok(Join::Crease {
            at: widest.at,
            angle: widest.bracket,
        });
    }
    let verdict = prove(&e, &claims, budget, stop)?;
    Ok(Join::Read {
        proved: verdict.proved,
        limit: verdict.limit,
        angle: widest,
    })
}
