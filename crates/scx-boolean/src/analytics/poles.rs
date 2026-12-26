// Written for solidcorex. Apache-2.0.
//! A ball's net taken for its sphere with its rounded poles made points (rows `PF7505`, `PF8809`):
//! what a caller asks that puts such a face on the sphere and says it repaired the net.

use scx_brep::op::{Mm, Warning, WarningKind};
use scx_brep::{EdgeShape, Entity, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::closure::closed_exactly;
use scx_surface::{Recognized, RepairedPole, Surface, SurfaceError};

/// A net taken for the sphere it is with its rounded poles made points ([`repaired`]), mm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Repair {
    /// How far at most that moved the net.
    pub by: f64,
    /// How far at most the sphere is from the stored net, `by` included.
    pub within: f64,
}

impl Repair {
    /// What an operation says of `face`, put on its sphere so ([`WarningKind::PolesMadePoints`]).
    #[must_use]
    pub const fn warning(self, face: FaceId) -> Warning {
        Warning {
            entity: Entity::Face(face),
            kind: WarningKind::PolesMadePoints {
                by: Mm::new(self.by),
                within: Mm::new(self.within),
            },
        }
    }
}

/// Whether the net of `f` may be put on the sphere `r` names though its side is owed beside a pole
/// ([`Owed::RoundedPole`] alone, row `PF7505`): with its rounded poles made points it is proved to take the
/// sphere's side over all of `over` ([`scx_surface::repaired_side`]), the sphere is within `acc` of the net and
/// that repair together, and each pole over `over` is a collapsed edge of the face, the face having no other.
/// `r` is of the net over `over` or more, and `over` holds the whole face: at an end of the net every use is
/// proved on the near side, so that only the padding of a box is cut away there, but for a rounding of its
/// stored angles past the seam of a closed net or past a pole, where the repair ends the trim at the pole
/// too ([`overrun`]; the answer's `within` counts either). A trim that runs further past an end, or at all
/// past any other, keeps the net. The net's own debt stands; the edit that takes it says the net
/// was repaired ([`Repair`]). `None` where any of it is not so.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`]; nothing else.
pub fn repaired(
    f: Face<'_>,
    r: &Recognized,
    over: &Extent2d,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Repair>, SurfaceError> {
    if r.owed != [Owed::RoundedPole] || !matches!(r.surface, Surface::Sphere(_)) {
        return Ok(None);
    }
    let side = match scx_surface::repaired_side(&r.surface, f.surface(), over, budget, stop) {
        Ok(Some(side)) => side,
        Err(e @ (SurfaceError::Exhausted(_) | SurfaceError::Stopped)) => return Err(e),
        Ok(None) | Err(_) => return Ok(None),
    };
    let Some(past) = overrun(f, over, &side.poles) else {
        return Ok(None);
    };
    let tol = acc.length().mm();
    let ends: Vec<Point3> = collapsed(f).collect();
    let poles: Vec<Point3> = side.poles.iter().map(|p| p.point).collect();
    let near = |a: &Point3, on: &[Point3]| on.iter().any(|b| (*a - *b).length() <= tol);
    let within = ((r.deviation.mm() + side.by.mm()).next_up() + past).next_up();
    let holds = !side.opposed
        && within <= tol
        && ends.len() == poles.len()
        && ends.iter().all(|p| near(p, &poles))
        && poles.iter().all(|p| near(p, &ends));
    Ok(holds.then_some(Repair {
        by: side.by.mm(),
        within,
    }))
}

/// How far past a pole of a net, or the seam of one that closes on itself, a use may run and still be said to
/// end there, by the end's own size where that is over 1: `64 eps max(1, |end|)`, the rounding of a pcurve's
/// stored angles and of its enclosure.
const ROUNDED: f64 = 64.0 * f64::EPSILON;

/// How far at most, in mm, a point of `f` is from the net's own points over `over`; `None` where a use is not
/// proved to stay in `over`, but for a rounding ([`ROUNDED`]) past the seam or one of the net's `poles`.
///
/// What the face covers ([`Face::uv_cover`]) is cut to the ends of a bounded direction without a word, be it
/// padding or trim that is cut away: a side of it at such an end, or past `over`, tells nothing, and there
/// every use is asked ([`scx_brep::UseGeom::overrun`]), an enclosure's padding told from a true step past.
///
/// A distance alone says nothing of the net's side past an end, so each step let by has its own reason:
///
/// - Past a pole the parallels are run the other way and the net's normal is turned, however small the step.
///   So the trim is ended at the pole, as a part of the repair: every point of the loops past it is moved
///   along its meridian to the pole's own line. That moves no point elsewhere and tears no loop (it is one
///   continuous map of them all), and what is left of the face is what was on the near side, where the side
///   is proved. The face has the pole as its collapsed edge ([`repaired`] asks it), so nothing but that
///   edge's own point is on the line. The loops on the sphere are written from the edges, not from these.
/// - Past the seam of a net that closes on itself, its first and last control points the same to the bit
///   ([`closed_exactly`]), where `over` is all its turn: the net read round again is its own first strip,
///   which `over` holds, and the side proved there is the side past the seam.
/// - Past the cut of a net that repeats, where `over` is all its turn, a point is a point of that turn: read
///   there, however far past, with no distance to count (row `PF5973`).
/// - At any other end nothing is known beyond, and no step is let by.
///
/// The distance is of the net as stored, whose last piece runs on past the end: no further than the step by
/// its greatest speed there.
fn overrun(f: Face<'_>, over: &Extent2d, poles: &[RepairedPole]) -> Option<f64> {
    let turn = poles.first()?.along;
    let whole = f.surface().domain();
    let b = f.uv_cover()?;
    let spans = |d: ParamDomain, lo: f64, hi: f64| matches!(d, ParamDomain::Bounded(e) if lo <= e.min() && e.max() <= hi);
    let round = match turn {
        ParamAxis::U => spans(whole.u, over.x_min(), over.x_max()),
        ParamAxis::V => spans(whole.v, over.y_min(), over.y_max()),
    };
    let seam =
        round && matches!(f.surface(), Surface::Nurbs(n) if closed_exactly(n, turn).is_some());
    let repeats = matches!(f.surface(), Surface::Nurbs(n) if n.period(turn).is_some() && {
        let own = n.domain();
        match turn {
            ParamAxis::U => over.x_min() <= own.x_min() && own.x_max() <= over.x_max(),
            ParamAxis::V => over.y_min() <= own.y_min() && own.y_max() <= over.y_max(),
        }
    });
    let past = |axis, at: f64, above| {
        let ends = if axis == turn {
            seam
        } else {
            poles.iter().any(|p| p.at == at)
        };
        let most = if ends {
            ROUNDED * at.abs().max(1.0)
        } else {
            0.0
        };
        f.uses().try_fold(0.0_f64, |far, u| {
            Some(far.max(u.geom().overrun(axis, at, above, most)?))
        })
    };
    let ends = |axis, d: ParamDomain, (lo, hi): (f64, f64), (least, most): (f64, f64)| {
        if axis == turn && repeats {
            return Some((0.0, 0.0));
        }
        let (cut_lo, cut_hi) = match d {
            ParamDomain::Bounded(e) => (least <= e.min(), e.max() <= most),
            _ => (false, false),
        };
        let clear = |held: bool, at, above| {
            if held {
                Some(0.0)
            } else {
                past(axis, at, above)
            }
        };
        Some((
            clear(lo <= least && !cut_lo, lo, true)?,
            clear(most <= hi && !cut_hi, hi, false)?,
        ))
    };
    let (u0, u1) = ends(
        ParamAxis::U,
        whole.u,
        (over.x_min(), over.x_max()),
        (b.x_min(), b.x_max()),
    )?;
    let (v0, v1) = ends(
        ParamAxis::V,
        whole.v,
        (over.y_min(), over.y_max()),
        (b.y_min(), b.y_max()),
    )?;
    let (u, v) = (u0.max(u1), v0.max(v1));
    if u == 0.0 && v == 0.0 {
        return Some(0.0);
    }
    let reached = Extent2d::from_bounds(
        (over.x_min() - u0).next_down(),
        (over.y_min() - v0).next_down(),
        (over.x_max() + u1).next_up(),
        (over.y_max() + v1).next_up(),
    )?;
    let jet = f.surface().jet1_over(reached)?;
    let speed = |d: Vec3<Ivl>| d.dot(d).sqrt();
    let far = (speed(jet.su) * Ivl::from(u) + speed(jet.sv) * Ivl::from(v)).hi;
    far.is_finite().then_some(far)
}

/// Whether every pole of `f` (its collapsed edges) is within `tol` of a pole of the sphere `s`; `true`
/// for any other surface.
#[must_use]
pub fn poles_stay(f: Face<'_>, s: &Surface, tol: f64) -> bool {
    let Surface::Sphere(b) = s else {
        return true;
    };
    let (o, z) = (
        b.frame().origin(),
        Vec3::from(b.frame().z()) * b.radius().mm(),
    );
    collapsed(f).all(|p| {
        let d = p - o;
        (d - z).length().min((d + z).length()) <= tol
    })
}

/// Where the collapsed edges of `f` are.
fn collapsed(f: Face<'_>) -> impl Iterator<Item = Point3> + '_ {
    f.uses()
        .map(scx_brep::Use::edge)
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .map(|e| e.start().point())
}
