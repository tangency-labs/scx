// Written for solidcorex. Apache-2.0.
//! Edge meets on NURBS faces (research 80 row `OF3n`): what the executive hands
//! `scx_local::replace_faces` for an asked face whose offset has no closed form.
//!
//! The offset of a NURBS face is the procedural [`Definition::Offset`] (77 `PK2`), and the
//! general surface intersection reads no procedural surface (research 75 §13.27). Its
//! certified net reads like any NURBS surface, so the face is put on the net and its edges
//! are met by the general method as 78 `LO3n` meets a NURBS face's: every traced branch held
//! to the boolean's bar, else refused by name.
//!
//! - **The net is the face.** It is fitted within the resolution's approximation tolerance
//!   (the bar a fitted entity is held to, half the zone) and must be certified there, folds
//!   included; otherwise [`NetWhy::Uncertified`]. Under `Proofs::Defer` (row PF2827, research
//!   99 §9.1a option (b)) the net is fitted by the pin's sampled rule and stands in where a
//!   certified one would (its stated estimate within the bar, folds still proved); the join
//!   records the deferral (`Owed::OffsetFit`). A deferred search that misses is refused as
//!   under Prove: the pin's retry certified is not ported.
//! - **Room to grow.** An outward offset moves a face's edges past its old box. The base is
//!   continued past its domain where it must be ([`scx_surface::extend`], the same surface
//!   on the old domain), and the net is fitted over the face's box grown past each side by
//!   the part of the face's extension margin (row `PT80`, [`crate::margin`]) that side's meets
//!   need: the farthest its neighbours' offsets meet its own on that side, read along each
//!   edge and at each corner, plus the offset; nothing past a side whose edges no section
//!   meets (a seam, a lamina edge, an edge whose faces move alike along it, which the join
//!   moves to its image over the edge's own `uv`). A continuation that falls short of the
//!   margin at a station of a side is asked again farther. The net is fitted and its bound
//!   certified over that box and no farther (the 12-06 ruling OFFSET MARGIN SIZED BY THE
//!   MEETS; 4567 #3, where the pin's one margin for every side reached a fold of the revolved
//!   wall's continuation that no meet needs). Where some asked face's continuation (the end
//!   pieces' own polynomial) is not proved to keep a normal past its box ([`keeps_normal`],
//!   [`Surface::normal_proved_over`], decided once for the join, before any fit), every NURBS
//!   face is continued as the pin's `extended_by_margin` continues it instead
//!   ([`scx_surface::extend_ruled_by_margin`]: Ruled, by the face's one margin, asked again
//!   farther where the grown rows fall short of it), where the offset is defined (row PF2933,
//!   ruled 12-11: a degree-4 quarter round continued 0.96 of its domain past its end lost its
//!   normal, SolidCraft's railed-loft shell, PF2625). Every face, not that face alone: its
//!   Natural neighbours' sections against its Ruled continuation left the shell's Full check
//!   undecided there. Ruled always, as the pin, moved seven builds the pin makes to refusals
//!   here (row PF2941).
//! - **Folds on the face.** The fold check reads the face's own box, not the margin (row
//!   `PF1908`, the pin's `refuse_folding_offset` over the face's `uv_domain`): a base
//!   continued past its domain may bend tighter there than anywhere on the face (a patch
//!   flat on a triangle, dipping past its hypotenuse, refused a wall the face allows). Past
//!   the face's box the net is the definition to its bound, folded or not, the definition
//!   proved to exist there before the fit (its base's normal, row PF3139: a Ruled
//!   continuation that turns back on itself is refused `Unbounded` up front); a meet that lands
//!   there is not proved regular, as the pin's is not. Within the box the fold is proved over
//!   the face's own part of it only (#20961, the pin's `TrimmedFace`, [`OnFace`]): a fill's
//!   patch runs past its trimmed loop, where nothing holds its curvature.
//! - **A whole turn.** The fit opens a periodic base, so its net has no period; where the box
//!   is one whole period of the base and the net's end rows are proved one curve, the net
//!   takes the period back, so a seam on it has its two uses a period apart.
//! - **A revolution.** A net read as a revolution (`scx_surface::offset_revolved`, the pin's
//!   `SurfOfRevolution`) is offset as the pin offsets it: the revolution of its offset
//!   meridian over the face's own domain (`SurfOfRevolution::create_offset_surface`), and the
//!   offset continued by the face's margins (the pin's `extended_by_margin` on the new
//!   surface). Continuing the base first would carry its meridian past the axis, where it is
//!   no revolution, and leave the fitted definition a fold it cannot decide (row `PF1737`:
//!   a bore through a spheroid, whose ellipse continued past its rims crosses the axis).
//! - **Within the net.** The replacement takes a new surface over the domain it is given
//!   (it continues only the kept neighbours, `LO3n`), so every face ends inside its net: an
//!   edge that would run past it does not close, and is refused as a gap.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, Face, FaceId, UvSide};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    ApproximateError, Definition, FaceRegion, OffsetError as SurfaceOffsetError, Place,
    ProceduralError, SideMargins, Surface, SurfaceError,
};

use crate::error::{NetWhy, OffsetFacesError, OffsetSurfaceError};
use crate::faces::offsets_by;
use crate::margin::extension_margins;
use crate::moved_round::{MovedRound, moved_round};
use crate::surface::{Apex, Regular, Route, clamped, offset_with, revolved};

/// An asked face's surface for the replacement, or why it has none.
pub(crate) enum Meet {
    /// A closed form (or the face's own surface): the replacement meets it as it is.
    Exact(Surface),
    /// A revolution's offset (the revolution of its offset meridian, continued by the face's
    /// margins), met as [`Meet::Exact`] is, with its fit's distance from the exact offset
    /// ([`Meet::fit`], row PF2849).
    Revolved {
        /// The offset, continued by the face's margins.
        net: Surface,
        /// The bound of its gap from the exact offset at the same `uv` over the source's
        /// domain (`scx_surface::RevolvedOffset::bound`); under `Proofs::Defer` the
        /// meridian fit's part of it is the fit's sampled estimate.
        bound: f64,
        /// Whether the meridian's fit was deferred under `Proofs::Defer` (`Owed::FitWithin`,
        /// row PF2826): the caller notes the deferral on the face (`Cx::defer_at`), as the
        /// fit's record ([`Meet::fit`]) is read by the replacement but not written on the body.
        deferred: bool,
    },
    /// The certified net (deferred under `Proofs::Defer`, module docs) that stands in for
    /// the face's offset: the face must end inside it.
    /// With the exact offset it stands in for (its base grown by the extension margin), on
    /// which a tangent-ended crease's stations are solved ([`crate::stations`]).
    Net {
        /// The net.
        net: Surface,
        /// The exact offset.
        exact: Surface,
        /// The net's certified bound from the exact offset (its fit accuracy); the sampled
        /// rule's stated estimate where the net is deferred.
        bound: f64,
        /// Whether the net was fitted by the pin's sampled rule under `Proofs::Defer`
        /// (`Owed::OffsetFit`, row PF2827): its bound is then an estimate, kept out of the
        /// join's fits map ([`Meet::fit`], row PF2873), and the caller notes the deferral on
        /// the face (`Cx::defer_at`, row PF2852).
        deferred: bool,
        /// What the base's continuation owes ([`scx_surface::extend_ruled_by_margin`]: the
        /// closure test's `Owed::SurfaceClosure`), for the caller to note on the face.
        owed: Vec<Owed>,
    },
    /// The fitted net of a round moved along its normals, and its rails on it.
    Round(MovedRound),
    /// No stand-in.
    No(NetWhy),
}

impl Meet {
    /// The fit accuracy of a stand-in fitted to the exact offset: a net's certified bound, a
    /// revolution's bound from its offset meridian's fit (row PF2849); `None` for a closed
    /// form, a moved round, no stand-in, or a fit deferred under `Proofs::Defer`, whose bound
    /// is only an estimate (only proved fits enter the join's fits map, rows PF2849, PF2873).
    pub(crate) fn fit(&self) -> Option<Accuracy> {
        match *self {
            Self::Net {
                bound,
                deferred: false,
                ..
            }
            | Self::Revolved {
                bound,
                deferred: false,
                ..
            } => Accuracy::new(Length::from_mm(bound)),
            Self::Net { deferred: true, .. }
            | Self::Revolved { deferred: true, .. }
            | Self::Exact(_)
            | Self::Round(_)
            | Self::No(_) => None,
        }
    }
}

/// The face's base continued past its box by the end pieces' own polynomial, each side by the
/// margin its meets need (module docs, "Room to grow"), and the box it is continued over. A
/// continuation refused (a rational end whose weight would not stay positive) leaves the base
/// as it is: the net then ends at its domain.
fn natural(
    face: Face<'_>,
    fb: Extent2d,
    distances: &BTreeMap<FaceId, f64>,
    zone: f64,
) -> (Surface, Extent2d) {
    let margins =
        extension_margins(face, distances, zone).map_or_else(SideMargins::default, |m| m.sides);
    scx_surface::extend_by_side_margins(face.surface(), fb, margins)
}

/// Whether a NURBS face moved by `along` keeps its normal over the [`natural`] continuation
/// past its own box, proved from a certified normal enclosure
/// ([`Surface::normal_proved_over`]; the face's own box left out, where the fold check
/// speaks). `true` for any other face and for a face not moved. Where one face's does not,
/// the join continues every NURBS face Ruled ([`meet_surface`]'s `ruled`; module docs, "Room
/// to grow"; row PF2933). The join asks it only of a face [`meet_revolved`] does not offset:
/// a revolution's base is not continued (row PF2946).
///
/// # Errors
///
/// The budget (one unit per piece) and the stop.
pub(crate) fn keeps_normal(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetSurfaceError> {
    if !matches!(face.surface(), Surface::Nurbs(_)) || along.mm() == 0.0 {
        return Ok(true);
    }
    let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
    let (natural, to) = natural(face, fb, distances, zone);
    let mut inside = |r: Extent2d| {
        let (a, b, c, e) = (r.min(), r.max(), fb.min(), fb.max());
        c.x <= a.x && c.y <= a.y && b.x <= e.x && b.y <= e.y
    };
    natural
        .normal_proved_over(to, &mut inside, budget, stop)
        .map_err(|e| match e {
            SurfaceError::Stopped => OffsetSurfaceError::Stopped,
            SurfaceError::Exhausted(e) => {
                OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(ProceduralError::Fit(
                    ApproximateError::Exhausted(e),
                )))
            }
            _ => OffsetSurfaceError::NoBox,
        })
}

/// Whether the join continues its NURBS faces Ruled: some asked face offset through a
/// continuation of its base (one not in `revolved`, [`meet_revolved`]) does not
/// [`keeps_normal`] (`meets` module docs, "Room to grow"; row PF2933). One continuation for
/// every such face. A revolution's offset is not continued from its base, so its own
/// continuation's normal does not decide the others' (row PF2946).
///
/// # Errors
///
/// [`offsets_by`]'s, with [`keeps_normal`]'s refusals (a missing box, the budget, the stop).
pub(crate) fn continued_ruled(
    body: &Brep,
    asks: &[(FaceId, Length)],
    revolved: &BTreeMap<FaceId, Meet>,
    distances: &BTreeMap<FaceId, f64>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetFacesError> {
    let keeps = offsets_by(body, asks, stop, |face, along| {
        if revolved.contains_key(&face.id()) {
            return Ok(true);
        }
        keeps_normal(face, along, distances, zone, budget, stop)
    })?;
    Ok(keeps.iter().any(|(_, _, _, keeps)| !keeps))
}

/// A NURBS face read as a revolution, offset by `along` as one on its own domain, then
/// continued by its margins (module docs, "A revolution"), decided by the net before
/// anything is fitted; `None` for any other face, a face not moved, and a revolution whose
/// offset [`revolved`] does not give (those go to [`meet_surface`]). The join asks this
/// first, of every face, so it knows which faces go through a continuation of their base
/// before it decides how to continue them ([`keeps_normal`], row PF2946).
///
/// # Errors
///
/// [`revolved`]'s refusals (a fold, a collapse, the stop) and a missing box.
pub(crate) fn meet_revolved(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    (aim, proofs): (f64, Proofs),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meet>, OffsetSurfaceError> {
    let s = face.surface();
    // perf: the certified meridian fit (`offset_revolved`) is most of the spheroid ring's
    // 30-40G op against the pin's 2.3-4.2G (docs/13, PF1737; SD row asked). Under
    // `Proofs::Defer` the fit is the pin's sampled one (row PF2826), noted by the caller.
    let Surface::Nurbs(_) = s else {
        return Ok(None);
    };
    if along.mm() == 0.0 {
        return Ok(None);
    }
    let Some((made, bound)) = revolved(s, along, (aim, proofs), budget, stop)? else {
        return Ok(None);
    };
    let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
    let margins =
        extension_margins(face, distances, zone).map_or_else(SideMargins::default, |m| m.sides);
    let (net, _) = scx_surface::extend_by_side_margins(&made.surface, fb, margins);
    Ok(Some(Meet::Revolved {
        net,
        bound,
        deferred: made.deferred.is_some(),
    }))
}

/// The surface `face` goes on when offset by `along` (along its natural normal), for a face
/// [`meet_revolved`] does not offset: the closed form where its kind has one, else the
/// certified net of its offset (module docs) within `aim`, fitted over the face's box grown
/// by its extension margin, `distances` being every moved face's offset along its outward
/// normal; a NURBS face's base continued Ruled where `ruled` (some face offset here does not
/// [`keeps_normal`]), else by [`natural`].
///
/// # Errors
///
/// The surface step's refusals ([`offset_with`]): a collapse, a fold, a missing box, the
/// budget, the stop.
pub(crate) fn meet_surface(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    (aim, proofs): (f64, Proofs),
    (zone, ruled): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meet, OffsetSurfaceError> {
    let s = face.surface();
    // The executive lets in no other procedural face (`join::kinds`).
    if matches!(s, Surface::Procedural(_)) {
        let made = moved_round(face, along, distances, aim, budget, stop)?;
        return Ok(made.map_or_else(Meet::No, Meet::Round));
    }
    let (base, over, regular, owed) = match s {
        Surface::Nurbs(_) if along.mm() != 0.0 => {
            let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
            let (base, to, owed) = if ruled {
                // The pin's one margin for every side.
                let margin = extension_margins(face, distances, zone).map_or(0.0, |m| m.all);
                scx_surface::extend_ruled_by_margin(s, fb, margin, budget, stop)
            } else {
                // Ruled past the sides where a neighbour's offset parts from this one's (a
                // join by extension, whose truth is the pin's tangent continuation, row
                // PF2409), Natural past the rest (module docs, "Room to grow").
                let m = extension_margins(face, distances, zone);
                let margins = m.map_or_else(SideMargins::default, |m| m.sides);
                let parted = m.map_or([false; 4], |m| m.parted);
                let (grown, to, mut owed) =
                    scx_surface::extend_ruled_past(s, fb, margins, parted, budget, stop);
                // The parted sides are read at stations, not proved (row PF2977).
                if m.is_some_and(|m| m.parted_read) {
                    owed.push(Owed::PartedSampled);
                }
                (grown, to, owed)
            };
            let over = clamped(to, &base.domain()).ok_or(OffsetSurfaceError::NoBox)?;
            // The fold is proved over the face's own box (module docs, "Folds on the face").
            (base, Some(over), Some(fb), owed)
        }
        _ => (s.clone(), None, None, Vec::new()),
    };
    let reach = || match (&over, s) {
        (Some(o), _) => Some(*o),
        (None, Surface::Cone(_)) => face.uv_extent(),
        (None, _) => face.uv_box(),
    };
    // The replacement makes the face's edges again: a cone is not held to its old radii.
    let on_face = OnFace(face);
    let regular = regular.map(|over| Regular {
        over,
        region: &on_face,
    });
    let made = offset_with(
        &base,
        along,
        (reach, regular),
        Apex::Remade,
        (aim, proofs),
        budget,
        stop,
    )?;
    if made.route != Route::Defined {
        return Ok(Meet::Exact(made.surface));
    }
    let Surface::Procedural(p) = &made.surface else {
        return Ok(Meet::No(NetWhy::Uncertified));
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(Meet::No(NetWhy::Uncertified));
    };
    // Under `Proofs::Defer` the net's bound is the pin's sampled estimate (row PF2827), taken
    // where a certified one would be; under Prove only a certified net is.
    let taken = match proofs {
        Proofs::Prove => o.proof().is_certified(),
        Proofs::Defer => o.proof().is_deferred_within(),
    };
    if !(taken && o.bound() <= aim) {
        return Ok(Meet::No(NetWhy::Uncertified));
    }
    let net = Surface::Nurbs(Arc::new(closed_where_base_is(o.net(), &base, o.over())));
    Ok(Meet::Net {
        net,
        exact: made.surface.clone(),
        bound: o.bound(),
        deferred: o.proof().deferred().is_some(),
        owed,
    })
}

/// A face's own part of its surface's parameter box, for the fold check (the pin's
/// `TrimmedFace`, #20961, `offset_executive/p2.rs`): a box is off the face or on it whole only
/// where the face's pcurves' enclosures prove it ([`Face::side_of_cell`]), and a point is on
/// the face where it is inside or near its boundary ([`Face::contains_uv`]), as the pin's
/// classifier calls a point on the boundary the face's.
///
/// The pin also keeps a box off the face only clear of the band within the face's tolerance
/// of its edges in space, where its classifier calls a point the face's; scx's region is its
/// pcurves', so a fold within that band but outside the pcurves is passed over here.
struct OnFace<'a>(Face<'a>);

impl FaceRegion for OnFace<'_> {
    fn place(&self, piece: Extent2d) -> Place {
        match self.0.side_of_cell(piece) {
            Some(UvSide::Inside) => Place::Inside,
            Some(UvSide::Outside) => Place::Outside,
            Some(UvSide::Near) | None => Place::Unknown,
        }
    }

    fn contains(&self, at: Point2) -> bool {
        matches!(self.0.contains_uv(at), Some(UvSide::Inside | UvSide::Near))
    }
}

/// `net`, fitted over `over` on `base`, with `base`'s period along each axis where `over` spans
/// exactly one period of it and [`NurbsSurface::with_period`] proves the net's two end rows one
/// curve (as [`scx_surface::Procedural`] records a net's periods). The fit opens a periodic
/// base, so its net carries no period; a face with a seam on it needs one (its two seam uses
/// lie a period apart). Elsewhere `net` as it is.
fn closed_where_base_is(net: &NurbsSurface<3>, base: &Surface, over: Extent2d) -> NurbsSurface<3> {
    let d = base.domain();
    let mut net = net.clone();
    for (axis, own, len) in [
        (ParamAxis::U, d.u, over.x_interval().length()),
        (ParamAxis::V, d.v, over.y_interval().length()),
    ] {
        #[allow(clippy::float_cmp)] // the box is the domain itself, not a computed span
        let whole = own.period() == Some(len);
        if net.period(axis).is_none()
            && whole
            && let Ok(closed) = net.clone().with_period(axis)
        {
            net = closed;
        }
    }
    net
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use core::f64::consts::FRAC_1_SQRT_2;

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// The ball of radius `r` as one NURBS face (Piegl and Tiller §8.5's 9 x 5 net), read as
    /// a revolution about `z`.
    fn nurbs_ball(r: f64) -> Brep {
        let h = FRAC_1_SQRT_2;
        let circle = [
            (1.0, 0.0, 1.0),
            (1.0, 1.0, h),
            (0.0, 1.0, 1.0),
            (-1.0, 1.0, h),
            (-1.0, 0.0, 1.0),
            (-1.0, -1.0, h),
            (0.0, -1.0, 1.0),
            (1.0, -1.0, h),
            (1.0, 0.0, 1.0),
        ];
        let meridian = [
            (0.0, -1.0, 1.0),
            (1.0, -1.0, h),
            (1.0, 0.0, 1.0),
            (1.0, 1.0, h),
            (0.0, 1.0, 1.0),
        ];
        let (mut pts, mut ws) = (vec![], vec![]);
        for (cx, cy, cw) in circle {
            for (mx, mz, mw) in meridian {
                pts.push([r * mx * cx, r * mx * cy, r * mz]);
                ws.push(cw * mw);
            }
        }
        let u = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let v = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
        let s = NurbsSurface::new(
            KnotVector::new(2, u).unwrap(),
            KnotVector::new(2, v).unwrap(),
            Net::new(9, 5, pts).unwrap(),
            Some(Net::new(9, 5, ws).unwrap()),
        )
        .unwrap();
        scx_make::nurbs_solid(s, &mut PlainCx::new().cx(&Document::default()))
            .unwrap()
            .body
    }

    /// Row PF2849: a revolution's offset carries its fit's distance from the exact offset
    /// (`Meet::fit`, the record the join puts in its fits map) under both `Proofs`, the
    /// deferral marked only under Defer; and the bound holds against the closed form, the
    /// ball of `r + d`, at a grid over the face's box (the radial gap is at most the gap at
    /// the same `uv`).
    #[test]
    fn a_revolved_offset_records_its_fit_under_prove_and_defer() {
        let (r, d) = (5.0, 2.0);
        let body = nurbs_ball(r);
        let face = body.faces().next().unwrap();
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let distances = BTreeMap::from([(face.id(), d)]);
        let fb = face.uv_box().unwrap();
        for proofs in [Proofs::Prove, Proofs::Defer] {
            let meet = meet_revolved(
                face,
                Length::from_mm(d),
                &distances,
                (aim, proofs),
                zone,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            let Meet::Revolved {
                net,
                bound,
                deferred,
            } = &meet
            else {
                panic!("not the revolved route under {proofs:?}");
            };
            assert_eq!(*deferred, proofs == Proofs::Defer);
            if proofs == Proofs::Prove {
                assert_eq!(meet.fit().unwrap().length().mm(), *bound);
            } else {
                assert!(meet.fit().is_none(), "a deferred fit is recorded");
            }
            assert!(*bound > 0.0 && *bound <= aim, "{bound:e} against {aim:e}");
            let (us, vs) = (fb.x_interval(), fb.y_interval());
            let n = 32_u32;
            for i in 0..=n {
                for j in 0..=n {
                    let a = f64::from(i) / f64::from(n);
                    let b = f64::from(j) / f64::from(n);
                    let uv = Point2::new(
                        us.min() + a * (us.max() - us.min()),
                        vs.min() + b * (vs.max() - vs.min()),
                    );
                    let p = net.point(uv);
                    let gap = ((p - Point3::ORIGIN).length() - (r + d)).abs();
                    assert!(
                        gap <= *bound,
                        "{proofs:?} at {uv:?}: {gap:e} past {bound:e}"
                    );
                }
            }
        }
    }

    /// A 60 x 20 plate 5 thick with a cubic Bezier bump on its side y = 0 (the #25306 case of
    /// `tests/pin_move_pm1_8c_d.rs`), and its bump wall: one NURBS face, no revolution.
    fn plate_with_a_bump() -> (Brep, FaceId) {
        use scx_num::frame::Frame;
        use scx_num::vector3d::Vec3;
        use scx_planar::{Region, Segment};
        let p = |x: f64, y: f64| Point2::new(x, y);
        let doc = Document::default();
        let region = Region::new(
            vec![
                Segment::line(p(10.0, 0.0), p(30.0, 0.0)),
                Segment::line(p(30.0, 0.0), p(30.0, -20.0)),
                Segment::line(p(30.0, -20.0), p(-30.0, -20.0)),
                Segment::line(p(-30.0, -20.0), p(-30.0, 0.0)),
                Segment::line(p(-30.0, 0.0), p(-10.0, 0.0)),
                Segment::Cubic {
                    start: p(-10.0, 0.0),
                    c1: p(-5.0, 10.0),
                    c2: p(5.0, 10.0),
                    end: p(10.0, 0.0),
                },
            ],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let body = scx_make::extrude(
            &region,
            &frame,
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap()
            .id();
        (body, wall)
    }

    /// Row PF2873: a net fitted to a NURBS face's offset enters the join's fits map
    /// (`Meet::fit`) with its certified bound under Prove; under Defer it is the pin's sampled
    /// fit (row PF2827), marked deferred, and its stated estimate enters no map. Both nets
    /// stand within the aim of the exact offset by their bound.
    #[test]
    fn a_deferred_offset_net_enters_no_fits_map() {
        let (body, wall) = plate_with_a_bump();
        let face = body.face(wall).unwrap();
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let d = 0.5;
        let distances = BTreeMap::from([(wall, d)]);
        for proofs in [Proofs::Prove, Proofs::Defer] {
            let meet = meet_surface(
                face,
                Length::from_mm(d),
                &distances,
                (aim, proofs),
                (zone, false),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let Meet::Net {
                bound, deferred, ..
            } = &meet
            else {
                panic!("not a net under {proofs:?}");
            };
            assert_eq!(*deferred, proofs == Proofs::Defer);
            assert!(*bound > 0.0 && *bound <= aim, "{bound:e} against {aim:e}");
            match proofs {
                Proofs::Prove => assert_eq!(meet.fit().unwrap().length().mm(), *bound),
                Proofs::Defer => assert!(meet.fit().is_none(), "a deferred fit is recorded"),
            }
        }
    }

    /// Row PF2946: a NURBS face [`meet_revolved`] offsets as a revolution does not decide how
    /// the join continues the other faces. A frustum lofted from the circle of radius 5 at
    /// `z = 0` to the one of radius 0.5 at `z = 4.5`: its wall, continued past the top by the
    /// margin its meet with the cap needs (1.1 along a meridian that loses 0.71 of radius per
    /// unit), runs over the axis, where it has no normal, so it does not [`keeps_normal`]; but
    /// it is offset as the revolution of its offset meridian and never continued from its base,
    /// so the join stays Natural (on the base the join went Ruled).
    #[test]
    fn a_revolution_offset_face_whose_continuation_has_no_normal_keeps_the_join_natural() {
        use scx_make::loft::{Loft, Section, loft};
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector3d::Vec3;
        use scx_planar::Segment;
        let doc = Document::default();
        let sections: Vec<Section> = [(0.0, 5.0), (4.5, 0.5)]
            .into_iter()
            .map(|(z, r)| {
                Section::new(
                    Frame::new(
                        Point3::new(0.0, 0.0, z),
                        Vec3::new(0.0, 0.0, 1.0),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap(),
                    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
                )
            })
            .collect();
        let cut = loft(&sections, &Loft::new(), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let d = 1.0;
        let asks: Vec<(FaceId, Length)> =
            cut.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
        let distances: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
        let (aim, zone) = (cut.resolution().approx().mm(), cut.resolution().zone().mm());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let face = cut
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let along = offsets_by(&cut, &asks, &stop, |_, along| Ok(along))
            .unwrap()
            .into_iter()
            .find(|&(f, ..)| f == face.id())
            .unwrap()
            .2;
        assert!(
            !keeps_normal(face, along, &distances, zone, &mut budget, &stop).unwrap(),
            "the wall's own continuation keeps its normal"
        );
        let revolved = offsets_by(&cut, &asks, &stop, |face, along| {
            meet_revolved(
                face,
                along,
                &distances,
                (aim, Proofs::Prove),
                zone,
                &mut budget,
                &stop,
            )
        })
        .unwrap()
        .into_iter()
        .filter_map(|(face, _, _, meet)| Some((face, meet?)))
        .collect::<BTreeMap<FaceId, Meet>>();
        assert!(
            revolved.contains_key(&face.id()),
            "the wall is offset as a revolution"
        );
        let mut ruled = |rev: &BTreeMap<FaceId, Meet>| {
            continued_ruled(&cut, &asks, rev, &distances, zone, &mut budget, &stop).unwrap()
        };
        assert!(!ruled(&revolved));
        assert!(ruled(&BTreeMap::new()), "the base's decision");
    }
}
