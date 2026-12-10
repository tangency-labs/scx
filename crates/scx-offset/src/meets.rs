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
//!   wall's continuation that no meet needs).
//! - **Folds on the face.** The fold check reads the face's own box, not the margin (row
//!   `PF1908`, the pin's `refuse_folding_offset` over the face's `uv_domain`): a base
//!   continued past its domain may bend tighter there than anywhere on the face (a patch
//!   flat on a triangle, dipping past its hypotenuse, refused a wall the face allows). Past
//!   the face's box the net is the definition to its bound, folded or not; a meet that lands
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

use scx_brep::{Face, FaceId, UvSide};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, FaceRegion, Place, SideMargins, Surface};

use crate::error::{NetWhy, OffsetSurfaceError};
use crate::margin::extension_margins;
use crate::moved_round::{MovedRound, moved_round};
use crate::surface::{Apex, Regular, Route, clamped, offset_with, revolved};

/// An asked face's surface for the replacement, or why it has none.
pub(crate) enum Meet {
    /// A closed form (or the face's own surface): the replacement meets it as it is.
    Exact(Surface),
    /// A revolution's offset met as [`Meet::Exact`], its meridian's fit deferred under
    /// `Proofs::Defer` (`Owed::FitWithin`, row PF2826): the caller notes the deferral on the
    /// face (`Cx::defer_at`), as no record of the surface carries the fit's distance.
    Deferred(Surface),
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
    },
    /// The fitted net of a round moved along its normals, and its rails on it.
    Round(MovedRound),
    /// No stand-in.
    No(NetWhy),
}

/// The surface `face` goes on when offset by `along` (along its natural normal): the closed
/// form where its kind has one, else the certified net of its offset (module docs) within
/// `aim`, fitted over the face's box grown by its extension margin, `distances` being every
/// moved face's offset along its outward normal.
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
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meet, OffsetSurfaceError> {
    let s = face.surface();
    // The executive lets in no other procedural face (`join::kinds`).
    if matches!(s, Surface::Procedural(_)) {
        let made = moved_round(face, along, distances, aim, budget, stop)?;
        return Ok(made.map_or_else(Meet::No, Meet::Round));
    }
    // A net read as a revolution is offset as one on its own domain, then continued by its
    // margins (module docs, "A revolution"), decided by the net before anything is fitted.
    // perf: the certified meridian fit (`offset_revolved`) is most of the spheroid ring's
    // 30-40G op against the pin's 2.3-4.2G (docs/13, PF1737; SD row asked). Under
    // `Proofs::Defer` the fit is the pin's sampled one (row PF2826), noted by the caller.
    if let Surface::Nurbs(_) = s
        && along.mm() != 0.0
        && let Some(made) = revolved(s, along, (aim, proofs), budget, stop)?
    {
        let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
        let margins =
            extension_margins(face, distances, zone).map_or_else(SideMargins::default, |m| m.sides);
        let (net, _) = scx_surface::extend_by_side_margins(&made.surface, fb, margins);
        return Ok(match made.deferred {
            None => Meet::Exact(net),
            Some(_) => Meet::Deferred(net),
        });
    }
    let (base, over, regular) = match s {
        Surface::Nurbs(_) if along.mm() != 0.0 => {
            let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
            let margins = extension_margins(face, distances, zone)
                .map_or_else(SideMargins::default, |m| m.sides);
            // A continuation refused (a rational end whose weight would not stay positive)
            // leaves the base as it is: the net then ends at its domain.
            let (base, to) = scx_surface::extend_by_side_margins(s, fb, margins);
            let over = clamped(to, &base.domain()).ok_or(OffsetSurfaceError::NoBox)?;
            // The fold is proved over the face's own box (module docs, "Folds on the face").
            (base, Some(over), Some(fb))
        }
        _ => (s.clone(), None, None),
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
