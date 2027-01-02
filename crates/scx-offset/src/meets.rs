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
//!   records the deferral (`Owed::OffsetFit`). A deferred search that misses is fitted once
//!   more certified, as the pin retries it (#2996: a chamfer's ruled part moved by 1, its box
//!   running to where its rulings nearly meet, took 696 sampled knots and missed; certified it
//!   takes 92), and refused only where that has no net either. A net taken so owes
//!   `Owed::PinRetry`.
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
//!   here (row PF2941). The margin is more than the meets need: the offset's length on top of the
//!   reach, and more again where the grown rows are not shown to reach it. A run-on that narrows
//!   can come to a point inside it and lose its normal there, though every meet lies short of
//!   that: a turned side that draws in to its open end, shelled (#3728). Such a net is
//!   cut back before it is asked ([`crate::run_on_tip`]).
//!   Where the join isn't built with the shorter one it is refused for the lost normal.
//!   Any other net that has a point with no proved normal past the face, so that no offset is made
//!   there, stops on a side that goes on straight short of where the net or its offset is estimated
//!   to turn over ([`defined_or_cut`], row `PF12647`).
//! - **Folds on the face.** The fold check reads the face's own box, not the margin (row
//!   `PF1908`, the pin's `refuse_folding_offset` over the face's `uv_domain`): a base
//!   continued past its domain may bend tighter there than anywhere on the face (a patch
//!   flat on a triangle, dipping past its hypotenuse, refused a wall the face allows). Past
//!   the face's box the net is the definition to its bound, folded or not, the definition
//!   proved to exist there before the fit (its base's normal, row PF3139: a Ruled
//!   continuation that turns back on itself is refused `Unbounded` up front). What the built
//!   face takes of it is asked again once the join is made ([`folds_past`], row PF9117; the pin
//!   does not ask), a net that folds past the face is then cut to it ([`cut_past_folds`], row
//!   PF9058), and a crease that could not be made there is named for the fold
//!   ([`fold_behind`]). Within the box the fold is proved over
//!   the face's own part of it only (#20961, the pin's `TrimmedFace`, [`OnFace`]): a fill's
//!   patch runs past its trimmed loop, where nothing holds its curvature.
//! - **A whole turn.** The fit opens a periodic base, so its net has no period; where the box
//!   is one whole period of the base and the net's end rows are proved one curve, the net
//!   takes the period back, so a seam on it has its two uses a period apart.
//! - **A revolution.** A net read as a revolution (`scx_surface::offset_revolved`, the pin's
//!   `SurfOfRevolution`) is offset as the revolution of its offset meridian. The generator is
//!   continued by the face's margins first and its offset fitted over all of it
//!   (`scx_surface::continued_along_meridian`, row `PF5863`): the offset meridian is a fit, and
//!   continued past its range by its own polynomial it leaves the exact offset with nothing
//!   recorded. The continuation stops where the offset would fold or the meridian reach the
//!   axis, past which it is no revolution (row `PF1737`: a bore through a spheroid, whose
//!   ellipse continued past its rims crosses the axis). Past an end where a neighbour's offset
//!   parts from this one's it goes on straight along its end tangent, as any net does there (row
//!   `PF9013`; [`crate::margin`], "Where offsets part"), and as itself past a neighbour that stays
//!   or is open. A net proved an arc turned about an axis goes on round the arc past either (row
//!   `PF12894`, [`scx_surface::turned_arc_along_meridian`]), as one proved a cylinder, cone, sphere or
//!   torus goes on as that. The pin offsets the meridian over the
//!   face's own domain and continues the offset Ruled past every side (`extended_by_margin`):
//!   different on purpose past a neighbour that stays. An offset that passes the axis at an
//!   end of the face is cut there, and its net is not grown back to the face's box, which runs on
//!   past the cut (row `PF12326`): the pin too continues the cut surface from its own ends.
//!   A circle's arcs turned about the axis (a round's corner) offset to their torus, which
//!   the face takes whole (row `PF4546`): the pin keeps the `SurfOfRevolution`, scx the exact
//!   torus the closed-form sections read.
//! - **A screw.** A net read as a screw sweep (`scx_surface::net_screw`: a thread's flank,
//!   which SolidCraft records as a screw sweep and scx imports as its net), or a procedural
//!   screw sweep, is offset as the pin offsets the definition (`ScrewOffsetSection`, #14683):
//!   the screw of its offset generator on the face's own stations and `uv`, proved regular
//!   (row PF3907, ruled 12-14). Its profile is continued by the face's margins before it is
//!   offset, as a revolution's meridian is and for the same reason
//!   (`scx_surface::continued_along_profile`, row `PF6863`), and only as far as the offset is
//!   proved regular; past its turn the offset is continued by the same screw. The general route
//!   continued the flank's net past the axis.
//! - **Within the net.** The replacement takes a new surface over the domain it is given
//!   (it continues only the kept neighbours, `LO3n`), so every face ends inside its net: an
//!   edge that would run past it does not close, and is refused as a gap.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_brep::op::{Cx, MarginFold};
use scx_brep::{Brep, Face, FaceId, UvSide};
use scx_local::Fit;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    ApproximateError, ContinueAs, Definition, FaceRegion, Flaw, FoldProof, MarginCut, Offset,
    OffsetError as SurfaceOffsetError, OtherSides, Place, Procedural, ProceduralError,
    RevolvedError, SideMargins, Surface, SurfaceError,
};

use crate::error::{NetWhy, OffsetDefect, OffsetFacesError, OffsetSurfaceError};
use crate::faces::offsets_by;
use crate::margin::extension_margins;
use crate::moved_round::{MovedRound, moved_round};
use crate::run_on_tip::{past_tip, short_of_tip};
use crate::surface::{
    Apex, Regular, Route, SurfaceOffset, clamped, continued, continued_screw, fold_on, offset_with,
    revolved, screwed,
};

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
        /// The bound of its gap from the exact offset at the same `uv`, over its continuation
        /// too (`scx_surface::RevolvedOffset::bound`, `scx_surface::ScrewedOffset::bound`);
        /// under `Proofs::Defer` the
        /// meridian fit's part of it is the fit's sampled estimate.
        bound: f64,
        /// Whether the meridian's fit was deferred under `Proofs::Defer` (`Owed::FitWithin`,
        /// row PF2826): the caller notes the deferral on the face (`Cx::defer_at`), as the
        /// fit's record ([`Meet::fit`]) is read by the replacement but not written on the body.
        deferred: bool,
        /// The screw sweep `net` is the net of ([`scx_surface::Procedural::shared_net`]),
        /// for a thread flank's offset: the replacement cuts the net with a coaxial cylinder
        /// along the sweep's rows, as the pin's `thread_cylinder_section` (row `PF4280`).
        definition: Option<Arc<Procedural>>,
        /// Whether `net` is a NURBS net on the `uv` of the face's own, read as a revolution
        /// ([`Route::Revolved`]): at every `uv` of the two it is the face's offset to `bound`
        /// (row `PF7043`, [`crate::smooth::moved_edges`]).
        same_uv: bool,
        /// What the generator's continuation owes (the sides read for a parting, the growth's
        /// closure test; row PF9013), for the caller to note on the face.
        owed: Vec<Owed>,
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
        /// (`Owed::OffsetFit`, row PF2827): its bound is then an estimate, in the join's
        /// fits map marked deferred ([`Meet::fit`], rows PF2873, PF4296), and the caller notes
        /// the deferral on the face (`Cx::defer_at`, row PF2852).
        deferred: bool,
        /// What the base's continuation owes ([`scx_surface::extend_ruled_by_margin`]: the
        /// closure test's `Owed::SurfaceClosure`), for the caller to note on the face.
        owed: Vec<Owed>,
    },
    /// The fitted net of a round moved along its normals, and its rails on it.
    Round(MovedRound),
    /// A NURBS face's offset on the definition's route, not fitted yet: the join decides its
    /// crease meets on the implicit offset first and fits it after ([`Ask::fit`], row PF5792).
    Ask(Ask),
    /// No stand-in.
    No(NetWhy),
}

/// How a torus's exact image closes, which the net fitted to its offset then has to.
#[derive(Clone, Copy)]
struct Closes {
    /// The directions the image closes along.
    along: [bool; 2],
    /// Whether the image is a turn that leaves out an end of the face ([`Turn::cut`]): the net
    /// is refused where it does not close round the axis.
    cut: bool,
}

/// What [`meet_surface`] fits for a NURBS face on the definition's route, and the pin's implicit
/// offset its meets are decided on before ([`crate::surface::implicit`], row PF5792): the pin
/// joins `create_offset_surface`'s offsets (`close_loop_gap` deciding a loop's gap on them) and
/// approximates after; scx fits a net for the replacement, so the join meets the creases on
/// the implicit offsets ([`crate::stations::creases`]) and fits each face once that has not
/// refused.
pub(crate) struct Ask {
    /// The face's base, continued past its box.
    base: Surface,
    /// The offset.
    along: Length,
    /// The box the net is fitted over: the face's box grown by its margins, within `base`.
    over: Extent2d,
    /// The face's own box, where the fold is proved.
    regular: Extent2d,
    /// What the continuation owes.
    owed: Vec<Owed>,
    /// For a torus taken as its exact image: how the net closes.
    closes: Option<Closes>,
    /// The implicit offset of `base` over `over`.
    pub(crate) implicit: Surface,
    /// Why the face can't be had with its whole run-on, where `base` is cut back short of the point that
    /// narrows to ([`crate::run_on_tip`]): what a join that doesn't build with it is refused for.
    pub(crate) whole: Option<OffsetSurfaceError>,
    /// The body's zone: the join lets a runaway fit be fitted again at its floor (#33805).
    zone: f64,
    /// Where `base` had no normal before it was cut back ([`defined_or_cut`]), `None` for one not cut.
    pub(crate) undefined: Option<Extent2d>,
}

/// The nets fitted by [`Ask::fit`], by the thread that fitted them, read by the test that a
/// refusal at a crease met before the fits fits none (row PF5792).
#[cfg(test)]
pub(crate) static ASK_FITS: std::sync::Mutex<Vec<(std::thread::ThreadId, usize)>> =
    std::sync::Mutex::new(Vec::new());

/// The nets [`Ask::fit`] has fitted on this thread ([`ASK_FITS`]).
#[cfg(test)]
pub(crate) fn ask_fits() -> usize {
    let me = std::thread::current().id();
    ASK_FITS.lock().map_or(0, |m| {
        m.iter().find(|(t, _)| *t == me).map_or(0, |(_, n)| *n)
    })
}

impl Ask {
    /// The certified net (deferred under `Proofs::Defer`, module docs) of the face's offset,
    /// fitted over the box it was asked over (the face's box grown by its margins), or
    /// [`Meet::No`] where none is taken: [`meet_surface`]'s fit.
    ///
    /// # Errors
    ///
    /// The fit's refusals ([`crate::surface::fitted`]): a fold, the budget, the stop.
    pub(crate) fn fit(
        self,
        face: Face<'_>,
        (aim, proofs): (f64, Proofs),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Meet, OffsetSurfaceError> {
        let on_face = OnFace(face);
        let regular = Regular {
            over: self.regular,
            region: &on_face,
        };
        #[cfg(test)]
        if let Ok(mut m) = ASK_FITS.lock() {
            let me = std::thread::current().id();
            match m.iter_mut().find(|(t, _)| *t == me) {
                Some((_, n)) => *n += 1,
                None => m.push((me, 1)),
            }
        }
        let mut fit = |proofs: Proofs| -> Result<Meet, OffsetSurfaceError> {
            let made = crate::surface::fitted(
                &self.base,
                self.along,
                (self.over, Some(regular)),
                (aim, Some(self.zone), proofs),
                budget,
                stop,
            )?;
            let owed = self.owed.clone();
            Ok(taken_net(
                &made,
                &self.base,
                self.closes,
                owed,
                (aim, proofs),
            ))
        };
        let met = fit(proofs)?;
        if !(proofs.defers() && matches!(met, Meet::No(NetWhy::Uncertified))) {
            return Ok(met);
        }
        fitted_again(met, fit(Proofs::Prove))
    }
}

/// What a sampled net's miss `met` comes to, its face fitted `again` certified: that net, which owes
/// the retry, or the miss where the offset is refused one.
///
/// # Errors
///
/// What is no refusal of the offset, as itself: the budget, the stop, a defect.
fn fitted_again(
    met: Meet,
    again: Result<Meet, OffsetSurfaceError>,
) -> Result<Meet, OffsetSurfaceError> {
    match again {
        Ok(mut again) => {
            if let Meet::Net { owed, .. } = &mut again {
                owed.push(Owed::PinRetry);
            }
            Ok(again)
        }
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => Ok(met),
        Err(e) => Err(e),
    }
}

/// The net of a fitted offset `made` of `base` that stands in for a face's offset ([`Meet::Net`]),
/// or [`Meet::No`] where the proofs do not take it: certified under Prove, the sampled estimate
/// within the bar under `Proofs::Defer` and `Proofs::Sample` (row PF2827). Closed where the base
/// is, or along `closes` for a torus taken as its exact image.
fn taken_net(
    made: &SurfaceOffset,
    base: &Surface,
    closes: Option<Closes>,
    mut owed: Vec<Owed>,
    (aim, proofs): (f64, Proofs),
) -> Meet {
    let Surface::Procedural(p) = &made.surface else {
        return Meet::No(NetWhy::Uncertified);
    };
    let Definition::Offset(o) = p.definition() else {
        return Meet::No(NetWhy::Uncertified);
    };
    // Under `Proofs::Defer` the net's bound is the pin's sampled estimate (row PF2827),
    // taken where a certified one would be; under Prove only a certified net is.
    let taken = if proofs.defers() {
        o.proof().is_deferred_within()
    } else {
        o.proof().is_certified()
    };
    // A net whose fit at `aim` was given up or ended at its cap has the coarsest aim
    // (the pin's retry, #33805, [`crate::surface::refit_coarse`]): it is held to that aim, as
    // the pin raises the face's tolerance to the net's bound, and owes `Owed::PinRetry`.
    let refit = crate::surface::refit_coarse(&made.surface, aim);
    if !(taken && o.bound() <= if refit { o.aim() } else { aim }) {
        return Meet::No(NetWhy::Uncertified);
    }
    if refit {
        owed.push(Owed::PinRetry);
    }
    // a torus's fitted net closes where its exact image does (proved on the fitted net's
    // own end rows, as [`meet_surface`] does)
    let net = match closes {
        Some(c) => match closed_round(o.net().clone(), c) {
            Ok(net) => net,
            Err(why) => return Meet::No(why),
        },
        None => closed_where_base_is(o.net(), base, o.over()),
    };
    Meet::Net {
        net: Surface::Nurbs(Arc::new(net)),
        exact: made.surface.clone(),
        bound: o.bound(),
        deferred: o.proof().deferred().is_some(),
        owed,
    }
}

impl Meet {
    /// The fit of a stand-in fitted to the exact offset: a net's certified bound, a
    /// revolution's bound from its offset meridian's fit (row PF2849), each proved; a fit
    /// deferred under `Proofs::Defer` or `Proofs::Sample` is its stated estimate, marked
    /// deferred with what it owes (`Owed::OffsetFit` for a net, `Owed::FitWithin` for a
    /// meridian), which the replacement reads only where the proofs accept it (rows PF2873,
    /// PF4296). `None` for a closed form, a moved round or no stand-in.
    pub(crate) fn fit(&self) -> Option<Fit> {
        let (bound, basis) = match *self {
            Self::Net {
                bound, deferred, ..
            } => (
                bound,
                deferred.then_some(Basis::Deferred {
                    owed: Owed::OffsetFit,
                }),
            ),
            Self::Revolved {
                bound, deferred, ..
            } => (
                bound,
                deferred.then_some(Basis::Deferred {
                    owed: Owed::FitWithin,
                }),
            ),
            Self::Exact(_) | Self::Round(_) | Self::Ask(_) | Self::No(_) => return None,
        };
        let acc = Accuracy::new(Length::from_mm(bound))?;
        Some(match basis {
            None => Fit::Proved(acc),
            Some(basis) => Fit::Deferred { acc, basis },
        })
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
        .map_err(surface_error)
}

/// The pin's fold test of each asked NURBS face before anything past it is built (its
/// `refuse_singular_or_folding_offset`, `offset_executive/p2.rs`, WR-718: run on each face as
/// its offset surface is made, the first fold refusing, named by the least largest wall over
/// it and the faces after it, #33649's `least_fold_of_faces`), for every face [`meet_revolved`] does
/// not offset: [`crate::surface::fold_on`] over the face's own box, on the face's own part of
/// it ([`OnFace`]), as [`meet_surface`]'s fit reads it. A fold is the same refusal the fit's
/// fold check gives, found before [`keeps_normal`] reads any continuation and before any face
/// is extended or fitted (row PF4465: a shell of 12 into a sculpted box's walls spent most of
/// its 13G there before its first face's fold; the pin refuses at the first face).
///
/// # Errors
///
/// [`offsets_by`]'s, with [`crate::surface::fold_on`]'s refusals (a fold, no normal, the
/// budget, the stop) and a missing box.
pub(crate) fn folds_first(
    body: &Brep,
    asks: &[(FaceId, Length)],
    revolved: &BTreeMap<FaceId, Meet>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetFacesError> {
    // perf: one more fold check per moved NURBS face on a shell that builds (the fit's own
    // check runs again in `meet_surface`), measured in docs/research/88 "PF4465 as built".
    crate::faces::offsets_naming_least_fold(body, asks, stop, |face, along| {
        if revolved.contains_key(&face.id())
            || !matches!(face.surface(), Surface::Nurbs(_))
            || along.mm() == 0.0
        {
            return Ok(());
        }
        let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
        let Some(over) = clamped(fb, face.surface()) else {
            return Ok(());
        };
        fold_on(face.surface(), along, over, &OnFace(face), budget, stop)
    })
    .map(|_| ())
}

/// The first face of `made`, a join's result (`changes` its faces'), on a net run on past its
/// source face to a place where the offset has turned back on itself, as the refusal that names
/// the source face (row PF9117). [`folds_first`] and the fit read the fold over the source face
/// alone; the net past it need not be regular ("Folds on the face", module docs), but the part of
/// it the result's face takes has to be, or that face lies over itself there. So the fold is asked
/// again over the whole of each such face's own part ([`used`]), of the definition its net was
/// fitted to (`exacts`, by source face, on the net's own `uv`).
///
/// A wall whose base bends tighter past the face than anywhere on it (a parabola cut short of
/// its apex) folds there under a distance the face itself allows, and may still reach its
/// neighbour beyond the fold, so nothing else in the join refuses it. The pin asks no such
/// question (its `refuse_singular_or_folding_offset` reads the face's own domain).
///
/// Only a fold proved inside the face refuses ([`Offset::fold_proof`]). With the faces not proved
/// clear: a search that ended undecided, a part that has no box or runs out of the definition's
/// domain, a point with no normal.
///
/// # Errors
///
/// [`OffsetError::ContinuationUndefined`] with the source face and the box of the result's face;
/// the budget and the stop.
// perf: PF9117: one more fold check per face on a fitted net on every offset that builds, over
// the result's face where `folds_first` read the source's. Instructions added to a whole shell:
// 0.02% and 0.08% on two necks under a plate, 1.2% on one 1e-4 mm short of its fold,
// 0.14% on two swept walls, 3.7% on a form's box of six bicubic faces.
pub(crate) fn folds_past(
    (made, changes): (&Brep, &scx_brep::EntityChanges<FaceId>),
    nets: &[(FaceId, Surface)],
    exacts: &BTreeMap<FaceId, Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, crate::OffsetError> {
    let mut open = Vec::new();
    for (source, net) in nets {
        // A closed form is met as it is, a revolution's or a moved round's net has no such
        // definition: each is made by its own proof.
        let Some(Surface::Procedural(p)) = exacts.get(source) else {
            continue;
        };
        let Definition::Offset(o) = p.definition() else {
            continue;
        };
        for id in changes.kept(*source) {
            // A face the replacement put on another surface is not on this net's `uv`.
            let Some(face) = made.face(id).filter(|f| f.surface() == net) else {
                continue;
            };
            let Some((over, whole)) = used(face, &o.base().domain()) else {
                open.push(id);
                continue;
            };
            stop.check().map_err(|_| crate::OffsetError::Stopped)?;
            let within = Within(OnFace(face));
            match Offset::fold_proof(o.base(), o.distance(), (over, &within), budget, stop) {
                Ok(FoldProof::Clear) if whole => {}
                Ok(FoldProof::Folds { .. }) => {
                    return Err(crate::OffsetError::ContinuationUndefined {
                        face: *source,
                        wall: Length::from_mm(o.distance().mm().abs()),
                        cell: over,
                    });
                }
                Err(ProceduralError::Fit(ApproximateError::Stopped(_))) => {
                    return Err(crate::OffsetError::Stopped);
                }
                Err(ProceduralError::Fit(ApproximateError::Exhausted(_))) => {
                    return Err(crate::OffsetError::Exhausted);
                }
                // clear, but not all of the face asked; or neither proved; or no normal at a point
                Ok(FoldProof::Clear | FoldProof::Undecided { .. }) | Err(_) => open.push(id),
            }
        }
    }
    Ok(open)
}

/// What [`cut_past_folds`] did.
pub(crate) struct MarginsCut {
    /// The body with the nets cut, `None` where none was.
    pub(crate) body: Option<Brep>,
    /// The faces cut.
    pub(crate) moved: Vec<Moved>,
    /// The faces whose net folds past them still.
    pub(crate) folding: Vec<(FaceId, MarginFold)>,
}

/// A face whose net [`cut_past_folds`] cut.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Moved {
    /// The face the net was fitted for, of the body before the join.
    pub(crate) source: FaceId,
    /// The result's face.
    pub(crate) face: FaceId,
    /// How far (mm) the cut moved the net at most where the face reads it.
    pub(crate) by: f64,
}

/// What the surface health of a net says of its folds and creases, read once.
#[derive(Clone, Copy)]
struct Seen {
    folds: bool,
    creases: bool,
}

impl Seen {
    fn of(n: &NurbsSurface<3>, budget: &mut Budget) -> Result<Self, crate::OffsetError> {
        pay_for(n, budget)?;
        let flaws = scx_surface::nurbs_health(n).flaws;
        Ok(Self {
            folds: flaws.contains(&Flaw::Folds),
            creases: flaws.iter().any(|f| matches!(f, Flaw::Crease { .. })),
        })
    }
}

/// Charges for one reading or one cut of `n`: a unit, and one more for every 64 control points.
fn pay_for(n: &NurbsSurface<3>, budget: &mut Budget) -> Result<(), crate::OffsetError> {
    let units = u64::try_from(n.points().points().len() / 64).unwrap_or(u64::MAX);
    budget
        .charge(units.saturating_add(1))
        .map_err(|_| crate::OffsetError::Exhausted)
}

/// The faces of `made`, a join's result (`changes` its faces'), whose net lies further than `aim` from
/// what it stands for, each with how far at most: the bound its source's net was `fitted` to and what
/// a cut `moved` that face's own copy of it by. A source split or taken into another face is
/// reported on each face on its net, once, at the largest.
pub(crate) fn fits_past(
    fitted: &[(FaceId, f64)],
    (made, changes): (&Brep, &scx_brep::EntityChanges<FaceId>),
    nets: &[(FaceId, Surface)],
    moved: &[Moved],
    aim: f64,
) -> Vec<(FaceId, f64)> {
    let mut past: Vec<(FaceId, f64)> = Vec::new();
    for &(source, bound) in fitted {
        if bound <= aim && moved.iter().all(|m| m.source != source) {
            continue;
        }
        let net = nets.iter().find(|(f, _)| *f == source).map(|(_, s)| s);
        for face in changes
            .kept(source)
            .into_iter()
            .filter_map(|f| made.face(f))
        {
            let id = face.id();
            let cut = moved.iter().find(|m| m.source == source && m.face == id);
            if cut.is_none() && id != source && Some(face.surface()) != net {
                continue;
            }
            let bound = match cut {
                Some(m) if m.by > 0.0 => (bound + m.by).next_up(),
                _ => bound,
            };
            if bound <= aim {
                continue;
            }
            match past.iter_mut().find(|(f, _)| *f == id) {
                Some((_, most)) => *most = most.max(bound),
                None => past.push((id, bound)),
            }
        }
    }
    past
}

/// `made`, a join's result (`changes` its faces'), with each face on one of `nets` whose net folds
/// past the face cut down towards what the face uses ([`scx_surface::cut_margin`]). A net is made
/// over the face's margin, folded there or not ("Folds on the face", module docs), and what the
/// face takes of it was asked of [`folds_past`]: the rest is no part of the body, but the check
/// reads the whole surface, and so does whoever offsets the face again. (A chamfer 3 on a side
/// leaned in by 10 degrees, moved in by 4: its margin of 7 past the face reaches the place where
/// the lines across its bent rim cross.) The pin cuts such faces after its booleans alone
/// (`shrink_folded_faces`), at the box of the trims.
///
/// The part kept is a box that holds every use of the face, run on past the net's end or not
/// ([`used_whole`]). A net is cut first only at places that leave every span the face reads as
/// it is, bit for bit: what was proved of the face, its edges and its uses against the net is true of
/// the cut one. Where it folds or creases still, or has no such place (that chamfer is one span across, and
/// folds across), the other sides are cut at the box too, and then, where it does still between
/// the box and such a place (a foot chamfer that ends in a span a few micrometres wide, near the
/// apex of its offset, row `PF12647`), every side. Each is a cut of the net as it was fitted, not of the
/// one before. The first with no fold and no crease is taken, else the first with no fold. Where none
/// is, and the box ends on a sliver of a span that the source's own knots left at the net's end, the
/// span before it runs on over the sliver ([`scx_surface::run_on_past_sliver`]). How far
/// it moves the net, proved, is added to what the uses and edges state
/// ([`Draft::recut_surface`]) and to the net's fit ([`fits_past`]). A net that cannot be cut so, or
/// folds still, is left whole and the face named.
///
/// A net that has a crease and no fold is cut alike where that takes the crease away, and else left as
/// it is, unnamed: the crease may be the face's own. So a net that comes out of here can have
/// one, and nothing is said of it: the health it is read by is sampled, too.
///
/// [`Draft::recut_surface`]: scx_brep::Draft::recut_surface
///
/// # Errors
///
/// [`crate::OffsetError::Stopped`] and [`crate::OffsetError::Exhausted`], asked before each net is read
/// and before each cut;
/// [`OffsetDefect::Finish`] for a body that does not finish.
// perf: the surface health of each net and, for one with a fold or a crease, the uses' enclosures (a unit
// of the budget for each use), up to three cuts and each piece's health once ([`pay_for`])
pub(crate) fn cut_past_folds(
    (made, changes): (&Brep, &scx_brep::EntityChanges<FaceId>),
    nets: &[(FaceId, Surface)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<MarginsCut, crate::OffsetError> {
    let mut cut = MarginsCut {
        body: None,
        moved: Vec::new(),
        folding: Vec::new(),
    };
    let zone = made.resolution().zone();
    let mut draft = None;
    for (source, net) in nets {
        cx.stop.check().map_err(|_| crate::OffsetError::Stopped)?;
        let Surface::Nurbs(n) = net else { continue };
        let seen = Seen::of(n, budget)?;
        let folding = seen.folds && scx_surface::net_turns_back(n);
        if !folding && !seen.creases {
            continue;
        }
        for id in changes.kept(*source) {
            let Some(face) = made.face(id).filter(|f| f.surface() == net) else {
                continue;
            };
            // two sources on one net that one face took in: its net is cut once, and the move is
            // charged to its uses once
            if let Some(&done) = cut.moved.iter().find(|m| m.face == id) {
                cut.moved.push(Moved {
                    source: *source,
                    ..done
                });
                continue;
            }
            if cut.folding.iter().any(|&(f, _)| f == id) {
                continue;
            }
            let uses = u64::try_from(face.uses().count()).unwrap_or(u64::MAX);
            budget
                .charge(uses)
                .map_err(|_| crate::OffsetError::Exhausted)?;
            let keep = used_whole(face, n);
            let mut best: Option<(MarginCut, Seen)> = None;
            let mut tried: Option<Extent2d> = None;
            let mut why = MarginFold::NotCut;
            for sides in [Some(OtherSides::Whole), Some(OtherSides::Inside), None] {
                cx.stop.check().map_err(|_| crate::OffsetError::Stopped)?;
                pay_for(n, budget)?;
                let piece = keep.and_then(|keep| match sides {
                    Some(other) => scx_surface::cut_margin(n, keep, other).ok(),
                    None => scx_surface::cut_margin_at_part(n, keep).ok(),
                });
                let Some(piece) = piece else {
                    why = MarginFold::NotCut;
                    continue;
                };
                // the piece just read, cut at the same places
                if tried.replace(piece.net.domain()) == Some(piece.net.domain()) {
                    continue;
                }
                why = MarginFold::StillFolds;
                let seen = Seen::of(&piece.net, budget)?;
                // the first with neither, else the first that does not fold
                if !seen.folds && (!seen.creases || best.is_none()) {
                    let sound = !seen.creases;
                    best = Some((piece, seen));
                    if sound {
                        break;
                    }
                }
            }
            // The box ends on a sliver of a span, which no cut may leave out (row PF13824)
            if folding && best.is_none() {
                cx.stop.check().map_err(|_| crate::OffsetError::Stopped)?;
                pay_for(n, budget)?;
                let run = keep.and_then(|keep| scx_surface::run_on_past_sliver(n, keep).ok());
                if let Some(piece) = run {
                    let seen = Seen::of(&piece.net, budget)?;
                    if !seen.folds {
                        best = Some((piece, seen));
                    }
                }
            }
            // a crease that is still there is the face's own, or none a cut takes away
            if !folding && best.as_ref().is_none_or(|(_, seen)| seen.creases) {
                continue;
            }
            let Some((MarginCut { net: piece, moved }, _)) = best else {
                cut.folding.push((id, why));
                continue;
            };
            let draft = draft.get_or_insert_with(|| made.edit());
            match draft.recut_surface(id, Surface::Nurbs(Arc::new(piece)), moved, zone) {
                Some(()) => {
                    cut.moved.push(Moved {
                        source: *source,
                        face: id,
                        by: moved,
                    });
                }
                None => cut.folding.push((id, MarginFold::NotCut)),
            }
        }
    }
    if let Some(draft) = draft.filter(|_| !cut.moved.is_empty()) {
        let (body, _) = draft
            .finish(cx.doc)
            .map_err(|un| crate::OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
        cut.body = Some(body);
    }
    Ok(cut)
}

/// A box holding every use of `face`, on the net `n`, run on past an end of the net or not
/// ([`Face::uv_whole`]), each side on the knot before it where every use is proved to stay on the near
/// side of that ([`scx_brep::UseGeom::stays`]): the box is an enclosure, and passes a knot the face
/// ends on by its rounding.
fn used_whole(face: Face<'_>, n: &NurbsSurface<3>) -> Option<Extent2d> {
    let whole = face.uv_whole()?;
    let stay = |axis, k: f64, above| face.uses().all(|u| u.geom().stays(axis, k, above));
    let low = |axis, t: f64| {
        let k = n.knots(axis).iter().copied().find(|&k| k > t);
        k.filter(|&k| stay(axis, k, true)).unwrap_or(t)
    };
    let high = |axis, t: f64| {
        let k = n.knots(axis).iter().copied().rev().find(|&k| k < t);
        k.filter(|&k| stay(axis, k, false)).unwrap_or(t)
    };
    let (u, v) = (ParamAxis::U, ParamAxis::V);
    Extent2d::from_bounds(
        low(u, whole.x_min()),
        low(v, whole.y_min()),
        high(u, whole.x_max()),
        high(v, whole.y_max()),
    )
}

/// The box holding all of `face` ([`Face::uv_cover`]: what runs past a closed net's cut too,
/// however far its knots are from zero) within a base's `domain`, and whether nothing had to be
/// taken off for that. A closed direction takes nothing off. `None` with no box, or none left.
fn used(face: Face<'_>, domain: &UvDomain) -> Option<(Extent2d, bool)> {
    let cover = face.uv_cover()?;
    let (lo, hi) = (cover.min(), cover.max());
    let end = |d: &ParamDomain, at: f64| match *d {
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => at,
        ParamDomain::Bounded(k) => at.clamp(k.min(), k.max()),
        ParamDomain::AtLeast { from, .. } => at.max(from),
        ParamDomain::AtMost { to, .. } => at.min(to),
    };
    let over = Extent2d::from_bounds(
        end(&domain.u, lo.x),
        end(&domain.v, lo.y),
        end(&domain.u, hi.x),
        end(&domain.v, hi.y),
    )?;
    Some((over, over == cover))
}

/// [`OnFace`] for a fold that is to be proved on the face: a point near its boundary is not told
/// to be on it.
struct Within<'a>(OnFace<'a>);

impl FaceRegion for Within<'_> {
    fn place(&self, piece: Extent2d) -> Place {
        self.0.place(piece)
    }

    fn contains(&self, at: Point2) -> bool {
        self.0.0.contains_uv(at) == Some(UvSide::Inside)
    }
}

/// A surface query's refusal as the offset's: the stop, the budget, else no box to read.
pub(crate) fn surface_error(e: SurfaceError) -> OffsetSurfaceError {
    match e {
        SurfaceError::Stopped => OffsetSurfaceError::Stopped,
        SurfaceError::Exhausted(e) => OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(
            ProceduralError::Fit(ApproximateError::Exhausted(e)),
        )),
        _ => OffsetSurfaceError::NoBox,
    }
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

/// What the offset `made` holds of the face's box `fb`. Where a part of it is left, however thin, or
/// only the line the offset ends on, the checks of what is built judge it.
///
/// # Errors
///
/// [`RevolvedError::CrossesAxis`] at the parameter a revolution's offset was cut at, where all of the box
/// lies past that; [`OffsetSurfaceError::NoBox`] for any other offset that holds none of it.
fn held_box(fb: Extent2d, made: &SurfaceOffset) -> Result<Extent2d, OffsetSurfaceError> {
    if let Some(b) = clamped(fb, &made.surface) {
        return Ok(b);
    }
    let held = made.surface.domain();
    let passed = |e: Extent1d, p: &ParamDomain| match *p {
        ParamDomain::Bounded(k) if e.max() < k.min() => Some(k.min()),
        ParamDomain::Bounded(k) if e.min() > k.max() => Some(k.max()),
        _ => None,
    };
    let cut = passed(fb.x_interval(), &held.u).or_else(|| passed(fb.y_interval(), &held.v));
    Err(match (cut, made.route) {
        (Some(at), Route::Revolved) => {
            OffsetSurfaceError::Surface(SurfaceOffsetError::Revolved(RevolvedError::CrossesAxis {
                at,
            }))
        }
        _ => OffsetSurfaceError::NoBox,
    })
}

/// How [`meet_revolved`] fits an offset generator: within `aim`, a revolution's meridian and a
/// screw's profile each proved or sampled.
#[derive(Clone, Copy)]
pub(crate) struct MeetFits {
    pub(crate) aim: f64,
    pub(crate) revolution: Proofs,
    pub(crate) screw: Proofs,
    /// Whether a generator goes straight past an end where a neighbour's offset parts (row
    /// PF9013), as where the run-on is part of the result.
    pub(crate) straight: bool,
}

/// A NURBS face read as a revolution, continued along its meridian by its margins and offset
/// by `along` as one over all of it (module docs, "A revolution"), decided by the net before
/// anything is fitted; else a screw sweep (a NURBS net read as one, or a procedural one),
/// continued along its profile the same way and offset as the screw of its offset generator
/// (module docs, "A screw"); `None` for any other face, a face not moved, and a revolution
/// whose offset [`revolved`] does not give (those go to [`meet_surface`]). The join asks this
/// first, of every face, so it knows which faces go through a continuation of their base
/// before it decides how to continue them ([`keeps_normal`], row PF2946).
///
/// # Errors
///
/// [`revolved`]'s and [`screwed`]'s refusals (a fold, a collapse, regularity not proved, the
/// stop) and a missing box.
pub(crate) fn meet_revolved(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    fits: MeetFits,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meet>, OffsetSurfaceError> {
    let s = face.surface();
    let aim = fits.aim;
    // perf: the certified meridian fit (`offset_revolved`) is most of the spheroid ring's
    // 30-40G op against the pin's 2.3-4.2G (docs/13, PF1737; SD row asked). Under
    // `Proofs::Defer` the fit is the pin's sampled one (row PF2826), noted by the caller.
    if along.mm() == 0.0 {
        return Ok(None);
    }
    let grown_by = || {
        let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
        let m = extension_margins(face, distances, zone);
        let margins = m.map_or_else(SideMargins::default, |m| m.sides);
        let read = m.filter(|_| fits.straight);
        let parted = read.map_or([false; 4], |m| m.parted);
        let read = read.is_some_and(|m| m.parted_read);
        Ok::<_, OffsetSurfaceError>((fb, margins, parted, read))
    };
    // What the generator's continuation owes: the sides read at stations for a parting, and
    // the straight growth's own ([`scx_surface::extend_ruled_past`]).
    let mut owed = Vec::new();
    // A screw is continued along its profile before it is offset, as a revolution along its
    // meridian (row PF6863); `rest` is its turn's margins.
    // perf: the fit runs over the continuation as well.
    let screw = |budget: &mut Budget, owed: &mut Vec<Owed>| {
        let Some((read, _)) = scx_surface::as_screw(s) else {
            return Ok((None, None));
        };
        let (fb, margins, [_, _, low, high], read_parted) = grown_by()?;
        let Some((base, rest)) =
            continued_screw(&read, along, (fb, margins, [low, high]), budget, stop)?
        else {
            return Ok((None, None));
        };
        if read_parted {
            owed.push(Owed::PartedSampled);
        }
        let made = screwed(&base, along, (aim, fits.screw), budget, stop)?;
        Ok::<_, OffsetSurfaceError>((
            made.map(|(made, bound)| (made, bound, None)),
            Some((fb, rest)),
        ))
    };
    // A net read as a revolution is continued along its meridian before it is offset, so that
    // the fit of the offset meridian, and its bound, hold over the continuation too (row
    // PF5863); `rest` is what is left for the offset itself to be continued by.
    // perf: the net is read as a revolution up to three times more, and the fit runs over the
    // continuation as well.
    let grown = match s {
        Surface::Nurbs(n) if scx_surface::net_revolution(n).is_some() => {
            let (fb, margins, parted, read_parted) = grown_by()?;
            // A net proved a cylinder, cone, sphere or torus goes on as itself, whatever its
            // neighbours do, as in [`meet_surface`] (row PF1512).
            // perf: one recognition of the face where a neighbour moves too.
            let itself = !read_parted || {
                let acc = Accuracy::new(Length::from_mm(zone)).ok_or(OffsetSurfaceError::NoBox)?;
                scx_surface::continuation_for(s, fb, ContinueAs::Ruled, acc, budget, stop)
                    .map_err(surface_error)?
                    == ContinueAs::Natural
            };
            // So does an arc turned about an axis past its centre, a barrel's wall (row PF12894).
            // perf: that net is read once more, and grown once more where it is such an arc.
            let arc = if itself {
                None
            } else {
                let acc = Accuracy::new(Length::from_mm(zone)).ok_or(OffsetSurfaceError::NoBox)?;
                let d = along.mm();
                scx_surface::turned_arc_along_meridian(n, fb, margins, d, acc, budget, stop)
                    .map_err(surface_error)?
            };
            if let Some((base, rest)) = arc {
                Some((base, (fb, rest)))
            } else {
                let ruled = if itself { [false; 4] } else { parted };
                if !itself {
                    owed.push(Owed::PartedSampled);
                }
                continued(n, along, (fb, margins, ruled), budget, stop)?.map(
                    |(base, rest, owes)| {
                        owed.extend(owes);
                        (base, (fb, rest))
                    },
                )
            }
        }
        _ => None,
    };
    let (base, rest) = match &grown {
        Some((base, rest)) => (base, Some(*rest)),
        None => (s, None),
    };
    let (made, rest) = match s {
        Surface::Nurbs(_) => {
            if let Some(made) = revolved(base, along, (aim, fits.revolution), budget, stop)? {
                (Some(made), rest)
            } else {
                // A thread's flank read as its screw (row PF3907, ruled 12-14).
                owed.clear();
                screw(budget, &mut owed)?
            }
        }
        // A screw sweep of scx's own takes the route as it is.
        Surface::Procedural(_) => screw(budget, &mut owed)?,
        _ => (None, None),
    };
    let Some((made, bound, torus)) = made else {
        return Ok(None);
    };
    // A circle's arcs turned about the axis offset to a torus (`RevolvedOffset::torus`, row
    // PF4546): the replacement writes the face's pcurves again, so the face takes the torus
    // itself, closed in both directions (no margin to continue), as the pin's offset of a
    // torus is a torus. Decided by the reading, before anything is met.
    if let Some(t) = torus {
        return Ok(Some(Meet::Revolved {
            net: Surface::Torus(t),
            bound,
            deferred: made.deferred.is_some(),
            definition: None,
            same_uv: false,
            owed: Vec::new(),
        }));
    }
    let (fb, margins) = if let Some(rest) = rest {
        rest
    } else {
        let (fb, margins, ..) = grown_by()?;
        (fb, margins)
    };
    // An offset past the axis is cut there and ends in a pole (`scx_surface::offset_revolved`, "An
    // end off the axis"), and the face's box runs on past it. The net is grown from what the offset
    // holds: grown from the box it went on through the axis, its pole inside it (row PF12326).
    let fb = held_box(fb, &made)?;
    let (net, _) = scx_surface::extend_by_side_margins(&made.surface, fb, margins);
    // The replacement traces no procedural face: a screw's offset goes on its sweep's net (the
    // screw's quadratic lift on the source's stations), as the pin's face is that net, its
    // gap from the screw added to the fit's.
    let (net, bound, definition) = match (&net, made.route) {
        (Surface::Procedural(p), Route::Screwed) => (
            Surface::Nurbs(Arc::clone(p.shared_net())),
            bound + p.bound(),
            Some(Arc::clone(p)),
        ),
        _ => (net, bound, None),
    };
    let same_uv = matches!((s, &net), (Surface::Nurbs(_), Surface::Nurbs(_)))
        && matches!(made.route, Route::Revolved);
    Ok(Some(Meet::Revolved {
        net,
        bound,
        deferred: made.deferred.is_some(),
        definition,
        same_uv,
        owed,
    }))
}

/// The surface `face` goes on when offset by `along` (along its natural normal), for a face
/// [`meet_revolved`] does not offset: the closed form where its kind has one, else the
/// certified net of its offset (module docs) within `aim`, fitted over the face's box grown
/// by its extension margin, `distances` being every moved face's offset along its outward
/// normal; a NURBS face's base continued Ruled where `ruled` (some face offset here does not
/// [`keeps_normal`]), else by [`natural`].
///
/// `room` asks for the base grown past the sides it holds by that much (model length; sized by
/// an estimate, and what is built past the box it gets is refused): the
/// gap a near-tangent carried edge's offsets leave across it where they part (row PF3232,
/// [`crate::join`]), which the face's continuation fills as a join by extension does where
/// offsets part (`crate::margin`, "Where offsets part").
///
/// # Errors
///
/// The surface step's refusals ([`offset_with`]): a collapse, a fold, a missing box, the
/// budget, the stop.
pub(crate) fn meet_surface(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    (mut aim, proofs): (f64, Proofs),
    (zone, ruled, room): (f64, bool, SideMargins),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meet, OffsetSurfaceError> {
    // A torus whose neighbour's offset parts from its own past a side of its tube's end (a `v`
    // side) continues Ruled there, as a net does: the pin continues every face it extends Ruled
    // (`extended_by_margin`) and keeps a torus as itself only for a Natural ask
    // (`analytic_extended_sides`). Asked Ruled, the pin turns a torus's sides round its axis on
    // the torus itself (`revolution_turned_on`, the `u` sides) and extends only its tube's
    // sides as asked, straight along their end tangents (`Surface::extended_in_turn`, #32441).
    // So a torus parted only round its axis stays the exact torus below; one parted past its
    // tube's end takes the net's route on its exact NURBS image, in the same `uv` (row PF5101:
    // a hole's rim round that takes up the hole's side continues straight down past its tube's
    // end to the offset floor), its `u` sides on the torus: over a whole turn where the face
    // spans more than half of one ([`round_the_axis`]), else grown by at most a quarter of the
    // turn it leaves open (below). A torus made over its whole tube closes there, so it is never
    // extended past its tube's end: it stays the exact torus ([`tube_closed`]; rows PF5781,
    // PF5782).
    let torus_net;
    let mut turn = None;
    let parted_torus = match face.surface() {
        Surface::Torus(t)
            if along.mm() != 0.0
                && !ruled
                && !tube_closed(face)
                && extension_margins(face, distances, zone)
                    .is_some_and(|m| m.parted[2] || m.parted[3]) =>
        {
            Some(t)
        }
        _ => None,
    };
    let ruled_torus = parted_torus.is_some();
    let s = if let Some(torus) = parted_torus {
        // the zone round the axis, on the torus's longest circle there
        let near = zone / (core::f64::consts::TAU * (torus.major().mm() + torus.minor().mm()));
        let t = turn_of(face, near).ok_or(OffsetSurfaceError::NoBox)?;
        if !t.holds(face, zone) {
            return Ok(Meet::No(NetWhy::Turn));
        }
        // An end a hair past a quarter arc runs on by the arc before it, off the torus at the
        // same `uv` by what is spent here, the face's surface and its offset alike. A carried use
        // keeps its pcurve on the offset, so that comes off what the offset's own fit may take:
        // the two stay within `aim`, and the fit keeps half of it at least. The continuation
        // owes nothing: it leaves from the torus's own point and normal at the box's end.
        let (net, spent) = torus
            .to_nurbs_within(&t.image, 0.5 * aim, along.mm())
            .map_err(surface_error)?;
        aim -= spent;
        // a whole turn keeps its period, so the face's seam lies on the net's: proved on the
        // net's own end rows ([`NurbsSurface::with_period`]), since the face's box spans a turn
        // only to its rounding (1 + 2e-15 on row PF5101's rim round), not the domain's exact
        // length [`closed_where_base_is`] asks for
        let closes = Closes {
            along: [true; 2],
            cut: t.cut,
        };
        let closed = match closed_round(net, closes) {
            Ok(net) => net,
            Err(why) => return Ok(Meet::No(why)),
        };
        turn = Some(t);
        torus_net = Surface::Nurbs(Arc::new(closed));
        &torus_net
    } else {
        face.surface()
    };
    // The executive lets in no other procedural face (`join::kinds`).
    if matches!(s, Surface::Procedural(_)) {
        let made = moved_round(face, along, distances, aim, budget, stop)?;
        return Ok(made.map_or_else(Meet::No, Meet::Round));
    }
    if let Surface::Nurbs(n) = s
        && !ruled_torus
        && along.mm() != 0.0
        && let Some((net, bound)) = canal_offset(face, n, along, distances, (zone, ruled, room))
    {
        // The moved canal is the exact offset to the net's own distance from its canal: it
        // stands in for the face's offset as a certified net does, and is its own exact.
        return Ok(Meet::Net {
            exact: net.clone(),
            net,
            bound,
            deferred: false,
            owed: Vec::new(),
        });
    }
    let (base, over, regular, owed, straight) = match s {
        Surface::Nurbs(n) if along.mm() != 0.0 => {
            let fb = match turn {
                Some(t) => t.face,
                None => face.uv_box().ok_or(OffsetSurfaceError::NoBox)?,
            };
            // A net its certificate proves a plane, cylinder, cone, sphere or torus over its
            // box continues as itself, whatever is asked (row PF1512, the pin's
            // `analytic_extended_sides`): decided once, before anything is extended.
            let acc = Accuracy::new(Length::from_mm(zone)).ok_or(OffsetSurfaceError::NoBox)?;
            let analytic = !ruled_torus
                && scx_surface::continuation_for(s, fb, ContinueAs::Ruled, acc, budget, stop)
                    .map_err(surface_error)?
                    == ContinueAs::Natural;
            let (base, to, owed, straight) = if analytic {
                // Natural past every side, by the margins the other routes take there: the
                // pin's one margin with the Ruled join, each side's own past the meets else.
                let m = extension_margins(face, distances, zone);
                let margins = if ruled {
                    let all = m
                        .map_or(0.0, |m| m.all)
                        .max(room.u_min.max(room.u_max).max(room.v_min.max(room.v_max)));
                    SideMargins {
                        u_min: all,
                        u_max: all,
                        v_min: all,
                        v_max: all,
                    }
                } else {
                    let own = m.map_or_else(SideMargins::default, |m| m.sides);
                    SideMargins {
                        u_min: own.u_min.max(room.u_min),
                        u_max: own.u_max.max(room.u_max),
                        v_min: own.v_min.max(room.v_min),
                        v_max: own.v_max.max(room.v_max),
                    }
                };
                let (grown, to) = scx_surface::extend_by_side_margins(s, fb, margins);
                (grown, to, Vec::new(), Some([false; 4]))
            } else if ruled {
                // The pin's one margin for every side, at least a carried edge's gap.
                let margin = extension_margins(face, distances, zone)
                    .map_or(0.0, |m| m.all)
                    .max(room.u_min.max(room.u_max).max(room.v_min.max(room.v_max)));
                let (grown, to, owed) =
                    scx_surface::extend_ruled_by_margin(s, fb, margin, budget, stop);
                (grown, to, owed, Some([true; 4]))
            } else {
                // Ruled past the sides where a neighbour's offset parts from this one's (a
                // join by extension, whose truth is the pin's tangent continuation, row
                // PF2409), Natural past the rest (module docs, "Room to grow").
                let m = extension_margins(face, distances, zone);
                let own = m.map_or_else(SideMargins::default, |m| m.sides);
                let margins = SideMargins {
                    u_min: own.u_min.max(room.u_min),
                    u_max: own.u_max.max(room.u_max),
                    v_min: own.v_min.max(room.v_min),
                    v_max: own.v_max.max(room.v_max),
                };
                // The gap's room is grown Natural: a Ruled span that narrow (its joint only
                // tangent-continuous) made the net's refit run past 20 minutes on the refit
                // shell (PF3232). Over the gap's width (6.8e-4 there) the two continuations
                // were measured to differ by up to 3.3e-7, under the zone; the carried edge's
                // record is measured off the grown net either way (`crate::stations`).
                let mut parted = m.map_or([false; 4], |m| m.parted);
                // a torus's sides round its axis are turned on the torus, never Ruled (the
                // pin's `revolution_turned_on`): Natural growth of its exact image stays on it,
                // row by row. A whole turn has no side there: the net repeats along it, and its
                // seam is no edge to continue past
                let mut margins = margins;
                if ruled_torus {
                    (parted[0], parted[1]) = (false, false);
                    if n.param_domain(ParamAxis::U).period().is_some() {
                        (margins.u_min, margins.u_max) = (0.0, 0.0);
                    }
                    if n.param_domain(ParamAxis::V).period().is_some() {
                        (margins.v_min, margins.v_max) = (0.0, 0.0);
                        (parted[2], parted[3]) = (false, false);
                    }
                }
                // a torus widened to a whole turn round its axis is grown from that turn
                let grow = turn.map_or(fb, |t| t.image);
                let (mut grown, mut to, mut owed) =
                    scx_surface::extend_ruled_past(s, grow, margins, parted, budget, stop);
                // a partial turn round the axis (half a turn or less: a wider face is a whole
                // turn, [`round_the_axis`]) is turned on by at most a quarter of the turn it
                // leaves open, each side (the pin's `revolution_turned_on`, `Frame::quarter`),
                // so the grown image never wraps onto itself: grown by the side margins alone
                // a lobe's rim torus (0.854 of a turn, 1.89 past each side) went round more
                // than once and its edges found the other turn
                if ruled_torus && n.param_domain(ParamAxis::U).period().is_none() {
                    let quarter = 0.25 * (1.0 - (fb.x_max() - fb.x_min())).max(0.0);
                    to = Extent2d::from_bounds(
                        to.x_min().max(fb.x_min() - quarter),
                        to.y_min(),
                        to.x_max().min(fb.x_max() + quarter),
                        to.y_max(),
                    )
                    .unwrap_or(fb);
                    // and the grown image is cut there (an exact split): its Natural rows
                    // round the axis run on past the box, round the turn again and again
                    // (row PF5101's lobes, before they were a whole turn: u -2.4..4.5), where the new edges would
                    // find a second turn
                    if let Surface::Nurbs(g) = &grown {
                        let d = g.domain();
                        let keep = Extent2d::from_bounds(
                            to.x_min().max(d.x_min()),
                            d.y_min(),
                            to.x_max().min(d.x_max()),
                            d.y_max(),
                        )
                        .unwrap_or(d);
                        let cut = g
                            .restrict(&keep)
                            .map_err(|e| surface_error(SurfaceError::from(e)))?;
                        grown = Surface::Nurbs(Arc::new(cut));
                    }
                }
                // Ruled only past the net's own end ([`scx_surface::extend_ruled_past`])
                let (d, [u_min, u_max, v_min, v_max]) = (n.domain(), parted);
                let straight = [
                    u_min && fb.x_min() <= d.x_min(),
                    u_max && fb.x_max() >= d.x_max(),
                    v_min && fb.y_min() <= d.y_min(),
                    v_max && fb.y_max() >= d.y_max(),
                ];
                // The parted sides are read at stations, not proved (row PF2977).
                if m.is_some_and(|m| m.parted_read) {
                    owed.push(Owed::PartedSampled);
                }
                (grown, to, owed, (!ruled_torus).then_some(straight))
            };
            let over = clamped(to, &base).ok_or(OffsetSurfaceError::NoBox)?;
            // The fold is proved over the face's own box (module docs, "Folds on the face").
            (base, Some(over), Some(fb), owed, straight)
        }
        _ => (s.clone(), None, None, Vec::new(), None),
    };
    let reach = || match (&over, s) {
        (Some(o), _) => Some(*o),
        (None, Surface::Cone(_)) => face.uv_extent(),
        (None, _) => face.uv_box(),
    };
    // A NURBS base on the definition's route (not read as a revolution, [`offset_with`]'s
    // order) is not fitted here: the join meets its creases on the implicit offset first and
    // fits it after ([`Ask`], row PF5792).
    if let (Some(over), Some(regular), Surface::Nurbs(_)) = (over, regular, &base) {
        if let Some((made, ..)) = revolved(&base, along, (aim, Proofs::Prove), budget, stop)? {
            // the offset meridian turned on the image's own rows closes round the axis where the
            // image does, proved again on the new rows: an image that leaves out an end of the
            // face ([`Turn::cut`]) needs it, or that end has no place on the offset
            let open =
                matches!(&made.surface, Surface::Nurbs(n) if n.period(ParamAxis::U).is_none());
            if open && turn.is_some_and(|t| t.cut) {
                return Ok(Meet::No(NetWhy::Turn));
            }
            return Ok(Meet::Exact(made.surface));
        }
        let own = match s {
            Surface::Nurbs(n) => straight.map(|straight| (&**n, straight)),
            _ => None,
        };
        // Which cut, by the net: a run-on that goes straight past every side and through the point all its
        // lines come together at is cut short of that point before it is asked; any other is asked as it
        // is, and cut where it has no normal
        let past = match own {
            Some((own, _)) if ruled && straight == Some([true; 4]) => {
                past_tip(&base, own, over, budget, stop)?.map(|cell| (own, cell))
            }
            _ => None,
        };
        let cut = match past {
            Some((own, cell)) => {
                short_of_tip(&base, own, along, over, budget, stop)?.map(|cut| (cut, cell))
            }
            None => None,
        };
        let (base, over, whole, undefined) = if let Some(((base, over), cell)) = cut {
            let whole = no_normal(cell);
            // The fold check may end undecided just past the least radius the face bends with. Nothing made
            // of the shorter run-on stands there, but the fit would run to its cap twice before it is refused.
            if crate::surface::read_to_fold(s, along, (regular, &OnFace(face)), budget, stop)? {
                return Err(whole);
            }
            if let Err(e) =
                crate::surface::defined_past(&base, along, (over, regular), budget, stop)
            {
                // what is left is refused for the point it was cut short of
                return Err(match e.kind() {
                    ErrorKind::Refused | ErrorKind::Unsupported => whole,
                    _ => e,
                });
            }
            (base, over, Some(whole), None)
        } else {
            let (base, over, undefined) = defined_or_cut(
                (base, over, regular),
                own,
                (along, Length::from_mm(zone)),
                budget,
                stop,
            )?;
            (base, over, None, undefined)
        };
        let implicit = crate::surface::implicit(&base, along, over)?;
        let closes = match (turn, s) {
            (Some(t), Surface::Nurbs(n)) => Some(Closes {
                along: [ParamAxis::U, ParamAxis::V].map(|a| n.param_domain(a).period().is_some()),
                cut: t.cut,
            }),
            _ => None,
        };
        return Ok(Meet::Ask(Ask {
            base,
            along,
            over,
            regular,
            owed,
            closes,
            implicit,
            whole,
            zone,
            undefined,
        }));
    }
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
        (aim, Some(zone), proofs),
        budget,
        stop,
    )?;
    if made.route != Route::Defined {
        return Ok(Meet::Exact(made.surface));
    }
    // a torus's spindle, defined clear of its fold
    Ok(taken_net(&made, &base, None, owed, (aim, proofs)))
}

/// `grown`, a face's net continued for an offset by `along` over the box `over`, with the part of `over`
/// left and, for a net that was cut, where it had no normal: as it is where its normal is proved past the face's box `regular`
/// ([`crate::surface::defined_past`]), also where the offset alone turns over there. Elsewhere (a
/// cone's net run on through its apex) no offset of it can be made, and it is cut back where it or its
/// offset is taken to turn over past the whole net as it was, of which the face may use less
/// ([`scx_surface::offset_short_of_crossing`], an estimate, row `PF12647`; module docs, "Room to grow").
/// `res` is the resolution the cut net's rows are held to; `own` is that net and the sides that go on straight, `None` for one that is not cut.
///
/// # Errors
///
/// The first question's own for a net that is not cut, the same question's of the cut net, and
/// [`OffsetSurfaceError`] for the budget and the stop.
// perf: a net that is cut is asked twice; the others once, as the fit refuses on
fn defined_or_cut(
    (grown, over, regular): (Surface, Extent2d, Extent2d),
    own: Option<(&NurbsSurface<3>, [bool; 4])>,
    (along, res): (Length, Length),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Surface, Extent2d, Option<Extent2d>), OffsetSurfaceError> {
    let defined = |s: &Surface, over, budget: &mut Budget| {
        crate::surface::defined_past(s, along, (over, regular), budget, stop)
    };
    let cell = match defined(&grown, over, budget) {
        Ok(()) => return Ok((grown, over, None)),
        Err(OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(
            ProceduralError::Unbounded { cell },
        ))) => cell,
        Err(e) => return Err(e),
    };
    let (Surface::Nurbs(net), Some((own, straight))) = (&grown, own) else {
        return Err(no_normal(cell));
    };
    let (net, own, by) = (Arc::clone(net), own.domain(), (along.mm(), res));
    let cut = scx_surface::offset_short_of_crossing(net, own, by, straight, budget, stop)
        .map_err(surface_error)?;
    let cut = cut.and_then(|cut| {
        let cut = Surface::Nurbs(cut);
        let over = clamped(over, &cut)?;
        Some((cut, over))
    });
    let (cut, over) = cut.ok_or_else(|| no_normal(cell))?;
    defined(&cut, over, budget)?;
    Ok((cut, over, Some(cell)))
}

/// A continuation that has no normal over `cell`.
pub(crate) fn no_normal(cell: Extent2d) -> OffsetSurfaceError {
    let e = ProceduralError::Unbounded { cell };
    OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(e))
}

/// The offset of a net proved on a canal surface (a pin record's exact round,
/// [`NurbsSurface::canal`], row PF4452): the canal of the moved radius about the same
/// spine, its points moved along their radii ([`NurbsSurface::moved_on_canal`]), exact, as
/// the pin's `create_offset_surface` takes a round with a leader (`exact_offset`, then
/// `canal_of_radius`); continued past the face's sides Natural by the margins the analytic
/// route takes (a polynomial piece continued is the canal of the continued net and spine).
/// With it, its distance from the face's exact offset: the net's from its canal (the proof's
/// bound, [`scx_nurbs_surface::Canal::bound`]) scaled by the radii's ratio where it grows.
/// `None` without a canal, where the normal is not along the radius at the face's middle,
/// where the radius collapses, or where the moved net is refused: there the face takes its
/// offset as any net does.
fn canal_offset(
    face: Face<'_>,
    n: &NurbsSurface<3>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    (zone, ruled, room): (f64, bool, SideMargins),
) -> Option<(Surface, f64)> {
    let canal = n.canal()?;
    let fb = face.uv_box()?;
    let s = face.surface();
    let uv = Point2::new(fb.x_interval().mid(), fb.y_interval().mid());
    let w = if canal.map().along_v { uv.y } else { uv.x };
    let c = canal.centre(w)?;
    let normal = s.normal(uv, [scx_nurbs::Approach::Above; 2])?;
    let p = s.point(uv);
    let out = scx_num::vector3d::Vec3::new(p.x - c[0], p.y - c[1], p.z - c[2]);
    let cos = scx_num::vector3d::Vec3::from(normal).dot(out) / canal.radius();
    // the normal is along the radius on a canal: away from the spine or toward it
    if cos.is_nan() || cos.abs() <= 0.5 {
        return None;
    }
    let moved = canal.radius() + cos.signum() * along.mm();
    if moved.is_nan() || moved <= 0.0 {
        return None;
    }
    let net = n.moved_on_canal(moved)?.ok()?;
    let made = Surface::Nurbs(Arc::new(net));
    let m = extension_margins(face, distances, zone);
    let margins = if ruled {
        let all = m
            .map_or(0.0, |m| m.all)
            .max(room.u_min.max(room.u_max).max(room.v_min.max(room.v_max)));
        SideMargins {
            u_min: all,
            u_max: all,
            v_min: all,
            v_max: all,
        }
    } else {
        let own = m.map_or_else(SideMargins::default, |m| m.sides);
        SideMargins {
            u_min: own.u_min.max(room.u_min),
            u_max: own.u_max.max(room.u_max),
            v_min: own.v_min.max(room.v_min),
            v_max: own.v_max.max(room.v_max),
        }
    };
    let bound = canal.bound() * (moved / canal.radius()).max(1.0);
    Some((
        scx_surface::extend_by_side_margins(&made, fb, margins).0,
        bound,
    ))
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

/// Whether `face`, on a torus, was made over its tube's whole turn ([`scx_brep::MadeOver`]: a
/// torus made whole, then cut down): the pin's surface keeps its domain, and a side where the
/// surface closes is never extended (`Surface::extended_sides`, a side "closed" in its
/// direction), so the tube's offset continues on the torus itself past the face's end, as the
/// pin's shell of a torus united with a ball (rows PF5781, PF5782). A round's tube, made over
/// its own region, leaves its tube open and continues Ruled there (row PF5101). Read on the
/// box as kept, a turn being `1` in `v`.
fn tube_closed(face: Face<'_>) -> bool {
    face.record()
        .made_box()
        .is_some_and(|b| b.y_max() - b.y_min() >= 1.0)
}

/// Where a parted torus face's exact image is made ([`turn_of`]).
#[derive(Clone, Copy, Debug)]
struct Turn {
    /// The face's box, within `image`.
    face: Extent2d,
    /// The box the image is made over: at most a turn round the axis (`u`).
    image: Extent2d,
    /// Whether the image leaves out an end of the face's box round the axis, so that what lies
    /// there is read a whole turn on, or on the image's end piece continued.
    cut: bool,
}

/// Where a parted torus face's image is made. Its box is the uv enclosure, not the uv box: the
/// uv box is the hull of the pcurves' enclosures, which may pass the region. Round the axis it
/// spanned 1.0042 turns for a face of one turn with its seam at 0.0989 of a turn (#32441), and a
/// torus has no image over more than a turn. Along the tube it passed a lobe's by 1e-3 of a
/// turn, and the straight continuation then left from there, 0.35 degrees off the tube's end
/// tangent. The enclosure still holds the whole face: the region lies within its loops,
/// `uv_extent` is the hull of their pcurves with each side short of the true extreme by at most
/// the extent search's tolerance, and `uv_enclosure` grows it by that tolerance on every side
/// and cuts it only by the uv box, which holds the region too. Where the region is not proved,
/// the extent is the uv box itself. The tube's end is so the loops' own but for that tolerance,
/// `1e-12` of a turn: a continuation leaves within `7e-12` of its reach of the end's tangent.
///
/// `near` is the zone round the axis, in the parameter ([`round_the_axis`]).
fn turn_of(face: Face<'_>, near: f64) -> Option<Turn> {
    Some(round_the_axis(
        face.uv_enclosure()?,
        face.uv_extent()?.x_min(),
        near,
    ))
}

/// A parted torus face's box `fb` round its axis (`u`) as the pin's shell takes it: a face
/// spanning more than half a turn is widened to a whole turn, its ends in the middle of the
/// turn it leaves open (`shell_seams::placement_with`: an open revolution of more than 180
/// degrees has its domain widened to 360 and its seam turned into the middle of the gap its
/// loops leave, #25686), so `revolution_turned_on` finds its sides round the axis closed and
/// grows them not at all; a narrower face keeps its box (its sides grown by at most a quarter
/// of the turn it leaves open, `Frame::quarter`). The pin's own test, on the face's span, so
/// chosen up front.
///
/// A box past a turn (a whole one with the enclosure's tolerance on its ends) is cut to the
/// turn from `from`, the least `u` the loops reach. Not to the turn about the box's middle: the
/// uv box may cut the tolerance off one end and not the other, and the middle would then leave
/// out a part of the face, and start the image a sliver before the face's seam. From `from` the
/// ends left out are the tolerance alone where the loops span no more than a turn, which
/// [`Turn::holds`] asks. The turn is then the face's box too: the image's own box, which the
/// extension grows from and the fold and the normal are proved over.
///
/// A turn that would start within `near` of a quarter arc's end starts there: from beside it the
/// image would have a sliver span at one of its ends, whose rows are apart by little more than
/// their rounding. What that leaves out, within the zone, is read a whole turn on, exactly, since
/// the turn closes; so no arc of a turn runs on past its end.
fn round_the_axis(fb: Extent2d, from: f64, near: f64) -> Turn {
    let kept = Turn {
        face: fb,
        image: fb,
        cut: false,
    };
    let open = 1.0 - (fb.x_max() - fb.x_min());
    if open >= 0.5 {
        return kept;
    }
    let over = |lo: f64, hi: f64| Extent2d::from_bounds(lo, fb.y_min(), hi, fb.y_max());
    let at_break = |lo: f64| {
        let quarter = 0.25 * (4.0 * lo).round();
        if (lo - quarter).abs() <= near {
            quarter
        } else {
            lo
        }
    };
    if open < 0.0 {
        let from = at_break(from);
        return over(from, from + 1.0).map_or(kept, |turn| Turn {
            face: turn,
            image: turn,
            cut: true,
        });
    }
    let to = fb.x_max() + 0.5 * open;
    let start = at_break(to - 1.0);
    // the turn from the break where that still holds the box
    let image = if start != to - 1.0 && start <= fb.x_min() && start + 1.0 >= fb.x_max() {
        over(start, start + 1.0)
    } else {
        over(to - 1.0, to)
    };
    image.map_or(kept, |image| Turn { image, ..kept })
}

impl Turn {
    /// Whether the image holds `face`, on a torus, to the zone: what its loops reach past a cut
    /// turn is shorter than `zone` in space, along the torus's longest circle round the axis
    /// (`v = 0`). Over so little every read past the cut is the face's point to far within the
    /// zone, however it is made: a whole turn on, where the net repeats, and on the end piece
    /// continued, where an offset reads it opened (they part with the square of the length
    /// past the cut); and the fold is proved beside it at the same `v`, where the torus bends
    /// the same. A face whose loops span more than that (a seam that leans round the axis) has
    /// parts at two places a turn apart, which one image does not keep apart: not built.
    fn holds(&self, face: Face<'_>, zone: f64) -> bool {
        if !self.cut {
            return true;
        }
        let Some(reach) = face.uv_extent() else {
            return false;
        };
        let at = |u: f64| face.surface().point(Point2::new(u, 0.0));
        let within = |cut: f64, end: f64| {
            let past = end - cut;
            // within a quarter turn the chord grows with the arc
            past <= 0.0 || (past < 0.25 && (at(end) - at(cut)).length() <= zone)
        };
        within(reach.x_min(), self.image.x_min()) && within(self.image.x_max(), reach.x_max())
    }
}

/// `net` closed along each axis `closes` names, where [`closed_where_closes`] proves it; and
/// refused where the image leaves out an end of the face ([`Turn::cut`]) and does not close
/// round the axis, so the end left out has no place on it.
fn closed_round(net: NurbsSurface<3>, closes: Closes) -> Result<NurbsSurface<3>, NetWhy> {
    let net = closed_where_closes(net, closes.along);
    if closes.cut && net.period(ParamAxis::U).is_none() {
        return Err(NetWhy::Turn);
    }
    Ok(net)
}

/// `net` with a period along each axis `along` names where [`NurbsSurface::with_period`]
/// proves its two end rows one curve; elsewhere as it is.
fn closed_where_closes(mut net: NurbsSurface<3>, along: [bool; 2]) -> NurbsSurface<3> {
    for (axis, ask) in [ParamAxis::U, ParamAxis::V].into_iter().zip(along) {
        if ask
            && net.period(axis).is_none()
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
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_planar::{Region, Segment, Sense};

    use super::*;

    /// Only a refusal of the certified fit leaves the sampled net's miss: its budget, its stop and a
    /// fault in it, each as deep in the error as the fit puts it, come out as they are.
    #[test]
    fn only_a_refused_second_fit_leaves_the_miss() {
        let again = |e: ApproximateError| {
            let e = SurfaceOffsetError::Definition(ProceduralError::Fit(e));
            fitted_again(
                Meet::No(NetWhy::Uncertified),
                Err(OffsetSurfaceError::Surface(e)),
            )
        };
        let miss = |r: &Result<Meet, _>| matches!(r, Ok(Meet::No(NetWhy::Uncertified)));
        assert!(miss(&again(ApproximateError::RunsIn)));
        assert!(miss(&fitted_again(
            Meet::No(NetWhy::Uncertified),
            Ok(Meet::No(NetWhy::Uncertified)),
        )));
        let stop = Stop::new();
        stop.set();
        for (e, kind) in [
            (
                ApproximateError::Defect { why: "no progress" },
                ErrorKind::Defect,
            ),
            (
                ApproximateError::Exhausted(Budget::new(0).charge(1).unwrap_err()),
                ErrorKind::Exhausted,
            ),
            (
                ApproximateError::Stopped(stop.check().unwrap_err()),
                ErrorKind::Cancelled,
            ),
        ] {
            let kept = again(e).map(|_| ()).unwrap_err();
            assert_eq!(kept.kind(), kind);
            let OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(ProceduralError::Fit(
                f,
            ))) = kept
            else {
                panic!("{kept:?}");
            };
            assert_eq!(f, e);
        }
    }

    /// The net of a certified second fit owes the pin's retry, beside what it owed: no shell's volume
    /// tells that it was fitted twice.
    #[test]
    fn a_net_of_the_second_fit_owes_the_retry() {
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let second = Meet::Net {
            net: plane.clone(),
            exact: plane,
            bound: 1e-6,
            deferred: false,
            owed: vec![Owed::SurfaceClosure],
        };
        let met = fitted_again(Meet::No(NetWhy::Uncertified), Ok(second)).unwrap();
        let Meet::Net { owed, .. } = met else {
            panic!("no net");
        };
        assert_eq!(owed, [Owed::SurfaceClosure, Owed::PinRetry]);
    }

    /// Every fit to `aim` under `proofs`.
    fn fits_under(aim: f64, proofs: Proofs) -> MeetFits {
        MeetFits {
            aim,
            revolution: proofs,
            screw: proofs,
            straight: true,
        }
    }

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

    /// Row PF12326: a barrel's side, an arc of radius 20 with its centre 10 past the axis, moved in by 9
    /// passes the axis at both rims and is cut there, each cut a pole. A face's box that reaches past a
    /// cut keeps what the offset holds: a sliver, or the line it ends on. Neither is grown past the pole.
    /// A box wholly past it is refused with the parameter of the cut.
    #[test]
    fn a_box_past_a_cut_pole_keeps_what_the_offset_holds() {
        let p = Point2::new;
        let end = 300.0_f64.sqrt() - 10.0;
        let profile = vec![
            Segment::line(p(0.0, 0.0), p(end, 0.0)),
            Segment::arc(p(-10.0, 10.0), p(end, 0.0), p(end, 20.0), Sense::Forward),
            Segment::line(p(end, 20.0), p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ];
        let doc = Document::default();
        let region = Region::new(profile, vec![], doc.resolution()).unwrap();
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::new(Point3::ORIGIN, x.cross(z), x).unwrap();
        let mut plain = PlainCx::new();
        let made = scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut plain.cx(&doc));
        let barrel = made.unwrap().body;
        let (side, net) = barrel
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Procedural(p) => Some((f, Surface::Nurbs(Arc::clone(p.shared_net())))),
                _ => None,
            })
            .unwrap();
        let fb = side.uv_box().unwrap();
        // the side's normal points out of the barrel
        let (made, ..) = revolved(
            &net,
            Length::from_mm(-9.0),
            (doc.resolution().approx().mm(), Proofs::Prove),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let held = made.surface.domain();
        let old = [fb.x_interval(), fb.y_interval()];
        // the meridian's direction is the one the cuts shortened, at both ends
        let cut = |old: Extent1d, p: ParamDomain| match p {
            ParamDomain::Bounded(k) => (old.min() < k.min() && k.max() < old.max()).then_some(k),
            _ => None,
        };
        let (cut_u, cut_v) = (cut(old[0], held.u), cut(old[1], held.v));
        let along_u = cut_u.is_some();
        assert!(along_u != cut_v.is_some(), "{old:?} on {held:?}");
        let whole = if along_u { old[0] } else { old[1] };
        let k = cut_u.or(cut_v).unwrap();
        let past = |lo: f64, hi: f64| {
            let e = Extent1d::new(lo, hi).unwrap();
            let (x, y) = if along_u { (e, old[1]) } else { (old[0], e) };
            Extent2d::from_intervals(x, y)
        };
        let kept = |b: Extent2d| {
            let b = held_box(b, &made).unwrap();
            if along_u {
                b.x_interval()
            } else {
                b.y_interval()
            }
        };
        let (lo, hi) = (k.min(), k.max());
        let same = |e: Extent1d, a: f64, b: f64| {
            assert_eq!(
                [e.min(), e.max()].map(f64::to_bits),
                [a, b].map(f64::to_bits)
            );
        };
        same(kept(past(hi.next_down(), whole.max())), hi.next_down(), hi);
        same(kept(past(hi, whole.max())), hi, hi);
        same(kept(past(whole.min(), lo.next_up())), lo, lo.next_up());
        same(kept(past(whole.min(), lo)), lo, lo);
        for (b, at) in [
            (past(hi.next_up(), whole.max()), hi),
            (past(whole.min(), lo.next_down()), lo),
        ] {
            let Err(OffsetSurfaceError::Surface(SurfaceOffsetError::Revolved(
                RevolvedError::CrossesAxis { at: named },
            ))) = held_box(b, &made)
            else {
                panic!("not refused at {at}");
            };
            assert_eq!(named.to_bits(), at.to_bits());
        }
        let margins = SideMargins::all(0.5);
        for b in [
            fb,
            past(hi.next_down(), whole.max()),
            past(hi, whole.max()),
            past(whole.min(), lo),
        ] {
            let b = held_box(b, &made).unwrap();
            let (net, _) = scx_surface::extend_by_side_margins(&made.surface, b, margins);
            let d = net.domain();
            let ParamDomain::Bounded(d) = (if along_u { d.u } else { d.v }) else {
                panic!("a net's domain: {d:?}");
            };
            same(d, lo, hi);
        }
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
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let meet = meet_revolved(
                face,
                Length::from_mm(d),
                &distances,
                fits_under(aim, proofs),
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
                ..
            } = &meet
            else {
                panic!("not the revolved route under {proofs:?}");
            };
            assert_eq!(*deferred, proofs.defers());
            let acc = Accuracy::new(Length::from_mm(*bound)).unwrap();
            if proofs == Proofs::Prove {
                assert_eq!(meet.fit(), Some(Fit::Proved(acc)));
            } else {
                assert_eq!(
                    meet.fit(),
                    Some(Fit::Deferred {
                        acc,
                        basis: Basis::Deferred {
                            owed: Owed::FitWithin
                        }
                    }),
                    "a deferred fit is marked deferred"
                );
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

    /// The block 40 x 40 x 20 with a hole of radius 5, 3 deep, its seam at `turn` of a turn, its
    /// rim rounded 3 (all of its side), and the round's face, on a torus.
    fn rim_round(turn: f64) -> (Brep, FaceId) {
        use scx_blend::{BlendAsk, Size, blend};
        use scx_brep::EdgeShape;
        use scx_num::frame::Frame;
        use scx_num::vector3d::Vec3;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let f = Frame::new(Point3::new(-20.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&f, [40.0, 40.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let (sin, cos) = scx_num::fmath::sin_cos(core::f64::consts::TAU * turn);
        let x = Vec3::new(cos, sin, 0.0);
        let f = Frame::new(Point3::new(0.0, 0.0, 17.0), Vec3::Z, x).unwrap();
        let cyl = scx_make::cylinder(&f, mm(5.0), mm(4.0), cx).unwrap().body;
        let holed = scx_boolean::boolean(&plate, &cyl, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let q = Point3::new(-5.0 * cos, -5.0 * sin, 20.0);
        let rim = holed
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![rim],
            size: Size::Radius(mm(3.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let body = blend(&holed, &[ask], cx).unwrap().done.body;
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap()
            .id();
        (body, round)
    }

    /// Row PF5101: a whole turn's box padded unequally at its ends (the uv box cuts the
    /// enclosure's tolerance off one end only) is cut to the turn from the face's own seam,
    /// wherever that lies, not to the one about its middle; every point of the padded box, past
    /// the cut at either end too, is then read on the image where the torus has it, and on the
    /// image continued straight past its tube's ends; and so is a trace that crosses the cut.
    #[test]
    fn a_box_padded_past_a_turn_is_cut_at_the_seam_and_read_a_turn_on() {
        let (body, round) = rim_round(0.0);
        let torus = body.face(round).unwrap().surface().clone();
        let (v0, v1) = (0.3, 0.45);
        for seam in [0.0, 0.098_937_707_704_096_4, 0.25, 0.77] {
            for pad in [1e-12, 1e-6, 0.02] {
                let what = format!("seam {seam} pad {pad}");
                let fb = Extent2d::from_bounds(seam - 3.0 * pad, v0, seam + 1.0 + pad, v1);
                let t = round_the_axis(fb.unwrap(), seam, 0.0);
                assert!(t.cut, "{what}");
                assert_eq!(t.image.x_min(), seam, "{what}");
                assert_eq!(t.image.x_max(), seam + 1.0, "{what}");
                assert_eq!(t.face, t.image, "{what}");
                let closes = Closes {
                    along: [true; 2],
                    cut: t.cut,
                };
                let net = closed_round(torus.to_nurbs(&t.image).unwrap(), closes).unwrap();
                let image = Surface::Nurbs(Arc::new(net));
                let margins = SideMargins {
                    v_min: 0.5,
                    v_max: 0.5,
                    ..SideMargins::default()
                };
                let (grown, to, _) = scx_surface::extend_ruled_past(
                    &image,
                    t.image,
                    margins,
                    [false, false, true, true],
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert!(to.y_min() < v0 && to.y_max() > v1, "{what}: {to:?}");
                let Surface::Nurbs(n) = &grown else {
                    panic!("{what}: not a net");
                };
                assert!(n.period(ParamAxis::U).is_some(), "{what}: no period kept");
                let holds = |uv: Point2| {
                    let want = torus.point(uv);
                    for s in [&image, &grown] {
                        let off = (s.point(uv) - want).length();
                        assert!(off < 1e-11, "{what}: {off:e} at {uv:?}");
                    }
                };
                let (lo, hi) = (seam - 3.0 * pad, seam + 1.0 + pad);
                for i in 0..=8 {
                    let v = v0 + (v1 - v0) * f64::from(i) / 8.0;
                    for u in [lo, seam - pad, seam, seam + 1.0 - pad, seam + 1.0, hi] {
                        holds(Point2::new(u, v));
                    }
                }
                // a line of the face's uv across the cut
                for i in 0..=40 {
                    let k = f64::from(i) / 40.0;
                    holds(Point2::new(seam + 0.9 + 0.2 * k, v0 + (v1 - v0) * k));
                }
            }
        }
    }

    /// Row PF5101: a box within a turn is not cut: widened to a whole one about the turn it
    /// leaves open past half a turn, kept short of that.
    #[test]
    fn a_box_within_a_turn_leaves_none_of_the_face_out() {
        for (lo, hi, image) in [(0.1, 0.9, [0.0, 1.0]), (0.2, 0.6, [0.2, 0.6])] {
            let fb = Extent2d::from_bounds(lo, 0.0, hi, 0.25).unwrap();
            let t = round_the_axis(fb, lo, 0.0);
            assert!(!t.cut && t.face == fb, "{t:?}");
            let got = [t.image.x_min(), t.image.x_max()];
            assert!((got[0] - image[0]).abs() < 1e-15, "{t:?}");
            assert!((got[1] - image[1]).abs() < 1e-15, "{t:?}");
        }
    }

    /// Row PF5101: an image that leaves out an end of the face is refused where it does not
    /// close round the axis (nine tenths of a turn here), and one that leaves out nothing keeps
    /// its open net; and a turn is refused where the loops reach past it by more than the zone.
    #[test]
    fn a_cut_turn_that_does_not_close_or_hold_the_face_is_refused() {
        let (body, round) = rim_round(0.3);
        let face = body.face(round).unwrap();
        let open = Extent2d::from_bounds(0.0, 0.3, 0.9, 0.45).unwrap();
        for cut in [true, false] {
            let net = face.surface().to_nurbs(&open).unwrap();
            let along = [true; 2];
            match closed_round(net, Closes { along, cut }) {
                Ok(net) => assert!(!cut && net.period(ParamAxis::U).is_none()),
                Err(why) => assert!(cut && why == NetWhy::Turn, "{why:?}"),
            }
        }
        let zone = body.resolution().zone().mm();
        let reach = face.uv_extent().unwrap();
        // the outer circle's length: 2 pi (8 + 3)
        let round = 22.0 * core::f64::consts::PI;
        for (past, held) in [(0.0, true), (0.5 * zone, true), (2.0 * zone, false)] {
            let to = reach.x_max() - past / round;
            let image = Extent2d::from_bounds(reach.x_min(), 0.3, to, 0.45).unwrap();
            let t = Turn {
                face: image,
                image,
                cut: true,
            };
            assert_eq!(t.holds(face, zone), held, "{past}");
        }
    }

    /// Row PF5101: the moved rim round, wherever its seam lies: its image is read as a revolution,
    /// so its offset is its offset meridian turned on the image's rows. It starts at the face's
    /// own seam and repeats from there, and a trace that runs on across the cut reads the offset
    /// torus on it.
    #[test]
    fn a_moved_rim_rounds_net_carries_a_trace_across_its_seam() {
        use scx_num::vector3d::Vec3;
        for seam in [0.0, 0.098_937_707_704_096_4, 0.3, 0.77] {
            let (body, round) = rim_round(seam);
            let face = body.face(round).unwrap();
            // the offset meridian's fit
            let aim = body.resolution().approx().mm();
            let (along, meet) = moved_rim(&body, round, 0.5).unwrap();
            let Meet::Exact(Surface::Nurbs(n)) = meet else {
                panic!("seam {seam}: not the turned meridian");
            };
            let own = face.uv_extent().unwrap();
            let d = n.domain();
            assert!(n.period(ParamAxis::U).is_some(), "seam {seam}: open");
            assert!(
                (d.x_min() - own.x_min()).abs() < 1e-11,
                "seam {seam}: {d:?}"
            );
            let net = Surface::Nurbs(n);
            for i in 0..=40 {
                let k = f64::from(i) / 40.0;
                let v = own.y_min() + own.y_interval().length() * (0.1 + 0.8 * k);
                let uv = Point2::new(d.x_max() - 0.1 + 0.2 * k, v);
                let normal = face.surface().normal(uv, [scx_nurbs::Approach::Above; 2]);
                let moved = face.surface().point(uv) + Vec3::from(normal.unwrap()) * along.mm();
                let off = (net.point(uv) - moved).length();
                assert!(off < aim, "seam {seam}: {off:e} at {uv:?}");
            }
        }
    }

    /// Row PF5101: what is left out past the cut folds where the turn kept does. The rim round of
    /// radius 3 moved toward its tube's centre folds at a wall of 3, wherever its seam lies, and
    /// builds short of it; and a strip of the torus past the cut alone, a third of the way
    /// round, on its own image, gives the same answer at each wall as the strip a turn back.
    #[test]
    fn a_fold_past_the_cut_is_the_fold_a_turn_back() {
        for seam in [0.0, 0.098_937_707_704_096_4, 0.3, 0.77] {
            let (body, round) = rim_round(seam);
            let torus = body.face(round).unwrap().surface().clone();
            for (wall, folds) in [(2.9, false), (3.1, true)] {
                let made = moved_rim(&body, round, wall);
                assert_eq!(made.is_err(), folds, "seam {seam} wall {wall}");
                let own = body.face(round).unwrap().uv_extent().unwrap();
                let along = moved_rim(&body, round, 0.5).unwrap().0.mm() * (wall / 0.5);
                for from in [own.x_min(), own.x_max()] {
                    let strip =
                        Extent2d::from_bounds(from, own.y_min(), from + 1.0 / 3.0, own.y_max())
                            .unwrap();
                    let image = Surface::Nurbs(Arc::new(torus.to_nurbs(&strip).unwrap()));
                    let made = revolved(
                        &image,
                        Length::from_mm(along),
                        (1e-6, Proofs::Prove),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    assert_eq!(made.is_err(), folds, "seam {seam} wall {wall} from {from}");
                }
            }
        }
    }

    /// Row PF5101: a face's box that ends a pcurve's error past a quarter arc, along the tube or
    /// round the axis, has no sliver span there: continued straight past its tube's end it runs
    /// down the cylinder the torus touches there, and its offset builds, on the offset torus and
    /// the offset cylinder.
    #[test]
    fn a_box_that_ends_a_hair_past_a_quarter_continues_from_the_tubes_end() {
        use scx_num::vector3d::Vec3;
        let (body, round) = rim_round(0.0);
        let face = body.face(round).unwrap();
        let Surface::Torus(t) = face.surface() else {
            panic!("not a torus");
        };
        let aim = body.resolution().approx().mm();
        // the tube's end at the hole's side: the torus's inner circle, radius 5
        let end = 0.5;
        let at = t.point(Point2::new(0.2, end)) - Point3::new(0.0, 0.0, 17.0);
        assert!((at.length() - 5.0).abs() < 1e-9, "{at:?}");
        for (past_u, past_v) in [(0.0, 3.9e-11), (3.9e-11, 0.0), (1e-9, 1e-9)] {
            let what = format!("past {past_u} {past_v}");
            let fb = Extent2d::from_bounds(0.1, 0.3, 0.25 + past_u, end + past_v).unwrap();
            let (net, spent) = t.to_nurbs_within(&fb, 0.5 * aim, 0.5).unwrap();
            assert!(spent < 1e-15, "{what}: {spent:e}");
            for axis in [ParamAxis::U, ParamAxis::V] {
                let k = net.knots(axis);
                assert!(
                    k.windows(2).all(|w| w[0] == w[1] || w[1] - w[0] > 0.01),
                    "{what}: {k:?}"
                );
            }
            let margins = SideMargins {
                v_max: 1.0,
                ..SideMargins::default()
            };
            let (grown, to, _) = scx_surface::extend_ruled_past(
                &Surface::Nurbs(Arc::new(net)),
                fb,
                margins,
                [false, false, false, true],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let d = 0.5;
            let offset = revolved(
                &grown,
                Length::from_mm(d),
                (1e-6, Proofs::Prove),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .unwrap()
            .0
            .surface;
            let sign = t.sense().sign();
            for i in 0..=20 {
                let k = f64::from(i) / 20.0;
                let u = 0.1 + 0.15 * k;
                let v = end + (to.y_max() - end) * k;
                let p = grown.point(Point2::new(u, v));
                assert!(
                    (scx_num::fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-8,
                    "{what}: {p:?} at {v}"
                );
                assert!(p.z <= 17.0 + 1e-8, "{what}: {p:?}");
                let q = offset.point(Point2::new(u, v));
                // the tube's outward normal there points to the axis
                let r = 5.0 - sign * d;
                assert!(
                    (scx_num::fmath::hypot(q.x, q.y) - r).abs() < 1e-6,
                    "{what}: {q:?} at {v}"
                );
                let uv = Point2::new(u, 0.3 + 0.2 * k);
                let n = t.normal(uv);
                let off = offset.point(uv) - (t.point(uv) + Vec3::from(n) * d);
                assert!(off.length() < 1e-6, "{what}: {off:?} at {uv:?}");
            }
        }
    }

    /// Row PF5101: a tube of radius 0.006, whose zone is a hundredth of its quarter arc, ending up
    /// to the cap past the quarter's end, continued 20 mm straight past it. The run-on arc still
    /// ends on the torus's own point and normal, so the line and its offset stay on the torus's
    /// tangent there and the line beside it, to rounding (a run-on by the arc's own formula parts
    /// from them by 1.66e-5 at the cap); and at every `uv` of the box the image, and the offset
    /// retained, are within what is said to be spent, and the fit, of the torus's.
    #[test]
    fn a_thin_tube_continued_far_leaves_from_its_own_end() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector3d::Vec3;
        use scx_surface::Torus;
        let mm = Length::from_mm;
        let f = Frame::new(Point3::new(0.0, 0.0, 17.0), Vec3::Z, Vec3::X).unwrap();
        let t = Torus::new(f, mm(5.006), mm(0.006), Sense::Forward).unwrap();
        let (aim, d, long) = (5e-6, 0.5, 20.0);
        let quarter = 0.25;
        // the parameter past the end, along the tube and round the axis; the cap is 2.5e-4
        for (past_u, past_v) in [(0.0, 3.9e-11), (0.0, 1e-5), (0.0, 2.49e-4), (1e-5, 2.49e-4)] {
            let what = format!("past {past_u} {past_v}");
            let fb = Extent2d::from_bounds(0.1, 0.3, quarter + past_u, 0.5 + past_v).unwrap();
            let (net, spent) = t.to_nurbs_within(&fb, 0.5 * aim, d).unwrap();
            assert!(spent <= 0.5 * aim, "{what}: {spent:e}");
            for axis in [ParamAxis::U, ParamAxis::V] {
                let k = net.knots(axis);
                assert!(
                    k.windows(2).all(|w| w[0] == w[1] || w[1] - w[0] > 0.01),
                    "{what}: {k:?}"
                );
            }
            let image = Surface::Nurbs(Arc::new(net));
            let margins = SideMargins {
                v_max: long,
                ..SideMargins::default()
            };
            let (grown, to, _) = scx_surface::extend_ruled_past(
                &image,
                fb,
                margins,
                [false, false, false, true],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let offset = revolved(
                &grown,
                mm(d),
                (aim - spent, Proofs::Prove),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .unwrap()
            .0
            .surface;
            let moved = |uv: Point2| t.point(uv) + Vec3::from(t.normal(uv)) * d;
            for i in 0..=20 {
                let k = f64::from(i) / 20.0;
                let u = 0.1 + (quarter + past_u - 0.1) * k;
                // on the box: near the break too, where the arc run on is off the most
                for v in [0.3 + (0.2 + past_v) * k, 0.5 - past_v * k, 0.5 + past_v * k] {
                    let uv = Point2::new(u, v);
                    let off = (grown.point(uv) - t.point(uv)).length();
                    assert!(off <= spent + 1e-13, "{what}: {off:e} at {uv:?}");
                    let off = (offset.point(uv) - moved(uv)).length();
                    assert!(off <= aim, "{what}: {off:e} at {uv:?}");
                }
                // past it: off the plane of the end's normal, and the offset off the one beside it
                let v = fb.y_max() + (to.y_max() - fb.y_max()) * k;
                let uv = Point2::new(fb.x_min(), v);
                let end = Point2::new(fb.x_min(), fb.y_max());
                let n = Vec3::from(t.normal(end));
                let off = (grown.point(uv) - t.point(end)).dot(n);
                assert!(off.abs() < 1e-9, "{what}: {off:e} at {uv:?}");
                let off = (offset.point(uv) - moved(end)).dot(n);
                assert!(off.abs() <= aim, "{what}: {off:e} at {uv:?}");
            }
            let far = grown.point(Point2::new(fb.x_min(), to.y_max()))
                - t.point(Point2::new(fb.x_min(), fb.y_max()));
            assert!(far.length() > 0.99 * long, "{what}: {:e}", far.length());
        }
    }

    /// Row PF5101: a turn whose seam lies within the zone of a quarter arc's end starts at that
    /// end, with no sliver span, and closes; beside it by more, at the seam; and the rim round
    /// moves the same with its seam there.
    #[test]
    fn a_turn_beside_a_quarter_starts_at_it() {
        use scx_num::vector3d::Vec3;
        let (body, round) = rim_round(0.0);
        let torus = body.face(round).unwrap().surface().clone();
        let near = 1.4e-7;
        for quarter in [0.0, 0.25, 0.75] {
            for (by, at_it) in [(1e-9, true), (-1e-7, true), (1e-6, false), (-1e-5, false)] {
                let what = format!("{quarter} {by}");
                let seam = quarter + by;
                let fb = Extent2d::from_bounds(seam - 1e-12, 0.3, seam + 1.0 + 1e-12, 0.45);
                let t = round_the_axis(fb.unwrap(), seam, near);
                assert_eq!(
                    t.image.x_min(),
                    if at_it { quarter } else { seam },
                    "{what}"
                );
                let Surface::Torus(torus) = &torus else {
                    panic!("not a torus");
                };
                let (net, spent) = torus.to_nurbs_within(&t.image, 2.5e-6, 0.5).unwrap();
                assert_eq!(spent, 0.0, "{what}");
                let spans = if at_it { 4 } else { 5 };
                assert_eq!(net.points().nrows(), 2 * spans + 1, "{what}");
                let closes = Closes {
                    along: [true; 2],
                    cut: t.cut,
                };
                let net = Surface::Nurbs(Arc::new(closed_round(net, closes).unwrap()));
                for u in [seam, seam + 0.4, quarter, seam + 1.0] {
                    let uv = Point2::new(u, 0.4);
                    let off = (net.point(uv) - torus.point(uv)).length();
                    assert!(off < 1e-11, "{what}: {off:e} at {uv:?}");
                }
            }
        }
        // beside the quarter, in the zone (1.4e-7) and out of it: the turned meridian each time
        for by in [1e-8, 2e-7, 1e-6, 1e-5, 1e-3]
            .into_iter()
            .flat_map(|by| [by, -by])
        {
            let (body, round) = rim_round(0.25 + by);
            let face = body.face(round).unwrap();
            let (along, meet) = moved_rim(&body, round, 0.5).unwrap();
            let Meet::Exact(net) = meet else {
                panic!("seam {by} past the quarter: not the turned meridian");
            };
            let own = face.uv_extent().unwrap();
            for i in 0..=8 {
                let uv = Point2::new(
                    own.x_min() + own.x_interval().length() * f64::from(i) / 8.0,
                    own.y_interval().mid(),
                );
                let normal = face.surface().normal(uv, [scx_nurbs::Approach::Above; 2]);
                let moved = face.surface().point(uv) + Vec3::from(normal.unwrap()) * along.mm();
                let off = (net.point(uv) - moved).length();
                // the straight run past the tube is on the meridian, so it is fitted, to the aim
                assert!(off < 5e-6, "seam {by}: {off:e} at {uv:?}");
            }
        }
    }

    /// The rim round `round` of [`rim_round`]'s `body` asked its offset with every face moved in
    /// by `wall`, as a shell asks it; with the distance along its natural normal.
    fn moved_rim(
        body: &Brep,
        round: FaceId,
        wall: f64,
    ) -> Result<(Length, Meet), OffsetSurfaceError> {
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let face = body.face(round).unwrap();
        let solid = |side| face.shell(side).region().is_solid();
        // toward the solid: against the outward normal
        let along = if solid(scx_brep::FaceSide::Front) {
            wall
        } else {
            -wall
        };
        let along = Length::from_mm(along);
        let distances = body.faces().map(|f| (f.id(), -wall)).collect();
        meet_surface(
            face,
            along,
            &distances,
            (aim, Proofs::Prove),
            (zone, false, SideMargins::default()),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|m| (along, m))
    }

    /// Rows PF2873, PF4296: a net fitted to a NURBS face's offset enters the join's fits map
    /// (`Meet::fit`) with its certified bound under Prove; under Defer and Sample it is the
    /// pin's sampled fit (row PF2827), and its stated estimate enters marked deferred at the
    /// `OffsetFit` bound site, never as proved. Both nets stand within the aim of the exact
    /// offset by their bound.
    #[test]
    fn a_deferred_offset_net_enters_the_fits_map_marked_deferred() {
        let (body, wall) = plate_with_a_bump();
        let face = body.face(wall).unwrap();
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let d = 0.5;
        let distances = BTreeMap::from([(wall, d)]);
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let meet = meet_surface(
                face,
                Length::from_mm(d),
                &distances,
                (aim, proofs),
                (zone, false, SideMargins::default()),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            // the net is fitted once the join has met the creases (row PF5792)
            let Meet::Ask(ask) = meet else {
                panic!("not asked under {proofs:?}");
            };
            let meet = ask
                .fit(face, (aim, proofs), &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let Meet::Net {
                bound, deferred, ..
            } = &meet
            else {
                panic!("not a net under {proofs:?}");
            };
            assert_eq!(*deferred, proofs.defers());
            assert!(*bound > 0.0 && *bound <= aim, "{bound:e} against {aim:e}");
            let acc = Accuracy::new(Length::from_mm(*bound)).unwrap();
            if proofs.defers() {
                assert_eq!(
                    meet.fit(),
                    Some(Fit::Deferred {
                        acc,
                        basis: Basis::Deferred {
                            owed: Owed::OffsetFit
                        }
                    }),
                    "a deferred fit is marked deferred"
                );
            } else {
                assert_eq!(meet.fit(), Some(Fit::Proved(acc)));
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
        use scx_make::loft::{Loft, LoftRules, Section, loft};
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
        let cut = loft(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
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
                fits_under(aim, Proofs::Prove),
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

    /// A 60 degree arc of radius 20 extruded 8, its arc wall put on its NURBS image (a
    /// rational quadratic over its own box), and that wall.
    fn arc_prism_image() -> (Brep, FaceId) {
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector3d::Vec3;
        use scx_planar::{Region, Segment};
        let p = |x: f64, y: f64| Point2::new(x, y);
        let doc = Document::default();
        let (c, h) = (10.0, 300.0_f64.sqrt());
        let region = Region::new(
            vec![
                Segment::arc(p(0.0, 0.0), p(c, h), p(-c, h), Sense::Forward),
                Segment::line(p(-c, h), p(c, h)),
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
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(8.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut d = body.edit();
        let face = body.face(wall).unwrap();
        let n = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(n));
        d.write_pcurves_fitting(wall, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, wall)
    }

    /// Issue #4013: a face of many spans whose fit ends at the search's cap meets the join by that
    /// net where it is within the coarser aim (a ten-thousandth of the distance), and owes the
    /// retry. A sheet wavy both ways, 40 spans each, moved by 0.5: refused as uncertified before.
    #[test]
    fn a_face_whose_fit_ends_at_the_cap_meets_by_that_net_and_owes_the_retry() {
        let (n, p) = (40_u32, 5);
        let mut knots = vec![0.0; p + 1];
        knots.extend((1..n).map(f64::from));
        knots.extend(vec![f64::from(n); p + 1]);
        let k = KnotVector::new(p, knots).unwrap();
        let count = k.point_count();
        let at: Vec<f64> = (0..count)
            .map(|i| k.knots()[i + 1..=i + p].iter().sum::<f64>() / 5.0)
            .collect();
        let c = |x: f64| scx_num::fmath::cos(core::f64::consts::FRAC_PI_2 * x);
        let points = at
            .iter()
            .flat_map(|&x| at.iter().map(move |&y| [x, y, 0.15 * c(x) * c(y)]))
            .collect();
        let net = Net::new(count, count, points).unwrap();
        let base = NurbsSurface::new(k.clone(), k, net, None).unwrap();
        let body = scx_make::nurbs_sheet(base, None, &mut PlainCx::new().cx(&Document::default()))
            .unwrap()
            .body;
        let face = body.faces().next().unwrap();
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let meet = meet_surface(
            face,
            Length::from_mm(0.5),
            &BTreeMap::from([(face.id(), 0.5)]),
            (aim, Proofs::Sample),
            (zone, false, SideMargins::default()),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let meet = match meet {
            Meet::Ask(ask) => ask
                .fit(
                    face,
                    (aim, Proofs::Sample),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap(),
            met => met,
        };
        let Meet::Net { bound, owed, .. } = &meet else {
            panic!("no net");
        };
        assert!(*bound > aim && *bound <= 0.5e-4, "{bound:e}");
        assert!(owed.contains(&Owed::PinRetry));
    }

    /// Row PF1512 (the pin's `analytic_extended_sides`): a NURBS face its certificate proves a
    /// cylinder continues as the cylinder past every side, whatever the join asks. The arc
    /// wall of radius 20, offset 1 under a Ruled join, goes on an exact surface whose points
    /// a tenth of the face's width past each side lie at radius 21; continued Ruled (as before
    /// the row) they stood 0.08 off it there.
    #[test]
    fn a_nurbs_face_proved_a_cylinder_continues_as_the_cylinder_under_a_ruled_join() {
        let (body, wall) = arc_prism_image();
        let face = body.face(wall).unwrap();
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let distances: BTreeMap<FaceId, f64> = body.faces().map(|f| (f.id(), 1.0)).collect();
        let (lo, hi) = (face.uv_box().unwrap().min(), face.uv_box().unwrap().max());
        let w = hi.x - lo.x;
        for ruled in [true, false] {
            let meet = meet_surface(
                face,
                Length::from_mm(1.0),
                &distances,
                (aim, Proofs::Prove),
                (zone, ruled, SideMargins::default()),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let Meet::Exact(exact) = &meet else {
                panic!("not exact under ruled {ruled}");
            };
            for u in [lo.x - 0.1 * w, lo.x, hi.x, hi.x + 0.1 * w] {
                let q = exact.point(Point2::new(u, lo.y + 1.0));
                let r = (q.x * q.x + q.y * q.y).sqrt();
                assert!(
                    (r - 21.0).abs() < 1e-9,
                    "radius {r} at u {u}, ruled {ruled}"
                );
            }
        }
    }

    /// SolidCraft's form box shelled `wall` mm in under `Proofs::Sample` (the data of
    /// `tests/form_box_shell.rs`): its result, and the nets [`Ask::fit`] fitted for it.
    fn form_box_shelled(wall: f64) -> (Result<Brep, crate::OffsetError>, usize) {
        let doc = Document::default();
        let body = scx_record::read_text(
            include_str!("../tests/data/form_box.scx.txt"),
            &doc,
            scx_record::Limits::default(),
        )
        .unwrap();
        let settings = scx_brep::op::Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let before = ask_fits();
        let made = crate::shell(
            &body,
            &[],
            Length::from_mm(-wall),
            crate::Join::Extend,
            &mut cx,
        )
        .map(|d| d.body);
        (made, ask_fits() - before)
    }

    /// The form box shelled 0.25 and 0.5 in is refused at a crease met on the implicit
    /// offsets before any net is fitted: no net is fitted (row PF5792; before, every face's net
    /// was fitted over its margin box first, 25 s and 380-450 s). At 0.125 each of its six
    /// faces is fitted once.
    #[test]
    fn a_form_box_refused_at_a_crease_fits_no_net_and_one_that_builds_fits_each_face_once() {
        for wall in [0.25, 0.5] {
            let (made, fits) = form_box_shelled(wall);
            assert!(
                matches!(
                    made,
                    Err(crate::OffsetError::Unsupported(
                        crate::OffsetUnsupported::Join {
                            why: crate::JoinWhy::Crease,
                            ..
                        }
                    ))
                ),
                "{wall}: {made:?}"
            );
            assert_eq!(fits, 0, "{wall}");
        }
        let (made, fits) = form_box_shelled(0.125);
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(fits, 6);
    }

    /// The part `part` of `net` as a sheet of one face.
    fn part_of(net: NurbsSurface<3>, part: Extent2d) -> Brep {
        let doc = Document::default();
        let bound = scx_make::Bound::Box(part);
        scx_make::nurbs_sheet(net, Some(&bound), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// What [`folds_past`] says of the one face of `sheet`, its net moved by `d` as the definition
    /// over `asked`: whether it is refused, else whether it is left open. No join is known to
    /// build a face the refusal reaches, so the result is made by hand: the sheet stands for the
    /// face the join wrote.
    fn past(sheet: &Brep, asked: Extent2d, d: f64) -> Result<bool, ()> {
        let face = sheet.faces().next().unwrap();
        let (id, net) = (face.id(), face.surface().clone());
        let exact = crate::surface::implicit(&net, Length::from_mm(d), asked).unwrap();
        let said = folds_past(
            (sheet, &scx_brep::Changes::default().faces),
            &[(id, net)],
            &BTreeMap::from([(id, exact)]),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        match said {
            Ok(open) => {
                assert!(open.iter().all(|f| *f == id), "{open:?}");
                Ok(!open.is_empty())
            }
            Err(crate::OffsetError::ContinuationUndefined { face, .. }) if face == id => Err(()),
            Err(e) => panic!("{e:?}"),
        }
    }

    /// The sheet `y = -x^2 / 2` over `x` in `[-2, 2]`, 3 high, `u` its `x`: its least radius, 1,
    /// is at `x = 0`.
    fn parabola() -> NurbsSurface<3> {
        let rows = [(-2.0, -2.0), (0.0, 2.0), (2.0, -2.0)];
        let points = rows
            .into_iter()
            .flat_map(|(x, y)| [0.0, 3.0].map(|z| [x, y, z]))
            .collect();
        NurbsSurface::new(
            KnotVector::new(2, vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// Row PF9117: a face on a net is asked for a fold over the part of the net it takes. Moved
    /// 1.2 toward its centres the parabola folds for `|x| < 0.36`.
    #[test]
    fn a_face_run_on_over_a_fold_is_refused_and_one_short_of_it_is_not() {
        let whole = Extent2d::from_bounds(-2.0, 0.0, 2.0, 3.0).unwrap();
        let asked = |to: f64, d: f64| {
            let part = Extent2d::from_bounds(-2.0, 0.0, to, 3.0).unwrap();
            past(&part_of(parabola(), part), whole, d)
        };
        let refused = [1.2, -1.2].map(|d| asked(2.0, d));
        assert!(
            refused.contains(&Err(())) && refused.contains(&Ok(false)),
            "{refused:?}"
        );
        for d in [-1.2, -0.9, 0.9, 1.2] {
            assert_eq!(asked(-0.5, d), Ok(false), "short of the fold, {d}");
        }
        for d in [-0.9, 0.9] {
            assert_eq!(asked(2.0, d), Ok(false), "under the least radius, {d}");
        }
    }

    /// Row PF9117: a move a rounding short of the least radius is regular all over, and the middle
    /// on `x = 0` cannot be told from a fold. The face is not refused for it, it owes the proof
    /// (`Owed::FoldPast`); a source face asked the same is refused as before.
    #[test]
    fn a_face_a_rounding_short_of_folding_owes_the_proof_and_is_not_refused() {
        let whole = Extent2d::from_bounds(-2.0, 0.0, 2.0, 3.0).unwrap();
        let d = 0.999_999_999_999_99;
        let said = [d, -d].map(|d| past(&part_of(parabola(), whole), whole, d));
        assert!(
            said.contains(&Ok(true)) && said.contains(&Ok(false)),
            "{said:?}"
        );
        let base = Surface::Nurbs(Arc::new(parabola()));
        let refused = [d, -d].map(|d| {
            Offset::fold_on(
                &base,
                Length::from_mm(d),
                (whole, &scx_surface::WholeBox),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .is_err()
        });
        assert_eq!(refused.iter().filter(|r| **r).count(), 1, "{refused:?}");
    }

    /// Row PF9117: a face that runs a little past the cut of a closed net is asked there too,
    /// however far the net's knots are from zero. On a net of period 1 with its knots about `2^45`
    /// the uv box takes 1/32 past the cut for a rounding ([`Face::uv_cover`]). The net is a
    /// rounded square, one corner tight (least radius 0.71, in the first 64th of the period), the
    /// others wider than 7; the face runs from a third of the way to 3/256 past the cut, over the tight
    /// corner's middle, so moved 1.2 inward it folds there and nowhere else.
    #[test]
    fn a_fold_just_past_the_cut_is_seen_however_far_the_knots_are() {
        // Four corners, each a parabola from side to side of the square: where the corner's piece
        // starts, in 64ths of the period, where on the side, and the corner.
        let ring = [
            (0.0, (0.0, 1.0), (0.0, 0.0)),
            (1.0, (1.0, 0.0), (22.0, 0.0)),
            (22.0, (22.0, 11.0), (22.0, 22.0)),
            (43.0, (11.0, 22.0), (0.0, 22.0)),
        ];
        // The ring's net from its `first` corner round, on the same numbers.
        let net = |from: f64, first: usize| {
            let round: Vec<_> = ring
                .iter()
                .copied()
                .chain(ring.iter().map(|&(k, a, b)| (k + 64.0, a, b)))
                .skip(first)
                .take(5)
                .collect();
            let mut knots = Vec::new();
            let mut points = Vec::new();
            for (i, &(k, on, corner)) in round.iter().enumerate() {
                let end = i == 0 || i == 4;
                knots.extend(vec![from + k / 64.0; if end { 3 } else { 2 }]);
                points.push(on);
                if i < 4 {
                    points.push(corner);
                }
            }
            let points = points
                .into_iter()
                .flat_map(|(x, y)| [0.0, 3.0].map(|z| [x, y, z]))
                .collect();
            NurbsSurface::new(
                KnotVector::new(2, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap(),
                Net::new(9, 2, points).unwrap(),
                None,
            )
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
        };
        let (out, far) = [34, 45].map(|n| scx_num::fmath::powi(2.0, n)).into();
        for from in [0.0, out, -out, far - 2.0, 2.0 - far] {
            // whether the uv box loses what runs past the cut
            let lost = from.abs() > out;
            let said = |past_cut: f64| {
                let part =
                    Extent2d::from_bounds(from + 22.0 / 64.0, 0.0, from + 1.0 + past_cut, 3.0)
                        .unwrap();
                // a trim across the cut is not made, so it is cut from the net opened at its start
                let sheet = part_of(net(from, 2), part);
                let id = sheet.faces().next().unwrap().id();
                let mut d = sheet.into_draft();
                d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net(from, 0)));
                let sheet = d.finish(&Document::default()).unwrap().0;
                let ends = sheet.faces().next().unwrap().uv_box().unwrap().x_max();
                (ends, [1.2, -1.2].map(|d| past(&sheet, part, d)))
            };
            assert_eq!(
                said(0.0),
                (from + 1.0, [Ok(false); 2]),
                "to the cut, from {from}"
            );
            let (ends, over) = said(3.0 / 256.0);
            assert_eq!(ends == from + 1.0, lost, "the uv box's end, from {from}");
            // the way that folds is refused, or, where the parameters' own rounding leaves no proof
            // of it, owed: never clear, as it is to the cut and as the other way is
            let folds = if lost { Ok(true) } else { Err(()) };
            assert!(
                over.contains(&folds) && over.contains(&Ok(false)),
                "past the cut, from {from}: {over:?}"
            );
        }
    }

    /// A flat strip `x` by `y` in 0 to 1 with rows at `xs`, of degree `p` on `knots`.
    fn strip(p: usize, knots: &[f64], xs: &[f64]) -> NurbsSurface<3> {
        let points = xs
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        NurbsSurface::new(
            KnotVector::new(p, knots.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(xs.len(), 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// Row PF9058: a net folded past its face is cut to it, or the face is named with why not.
    /// (The sheet stands for the face a join wrote.)
    #[test]
    fn a_fold_past_a_face_is_cut_off_or_named() {
        let ask = |net: &NurbsSurface<3>, end: f64, budget: &mut Budget, stop: &Stop| {
            let part = Extent2d::from_bounds(0.0, 0.0, end, 1.0).unwrap();
            let sheet = part_of(net.clone(), part);
            let id = sheet.faces().next().unwrap().id();
            let whole = Surface::Nurbs(Arc::new(net.clone()));
            let mut d = sheet.into_draft();
            d.face_mut(id).unwrap().surface = whole.clone();
            let doc = Document::default();
            let sheet = d.finish(&doc).unwrap().0;
            let settings = scx_brep::op::Settings::new();
            let mut scratch = scx_brep::op::Scratch::new();
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &scx_brep::op::NoTrace);
            let faces = scx_brep::Changes::default().faces;
            cut_past_folds((&sheet, &faces), &[(id, whole)], budget, &cx).map(|cut| {
                let ends = cut
                    .body
                    .as_ref()
                    .map(|b| match b.face(id).unwrap().surface() {
                        Surface::Nurbs(n) => n.knot_vector(ParamAxis::U).ends().1,
                        s => panic!("{s:?}"),
                    });
                let why: Vec<_> = cut.folding.iter().map(|(_, why)| *why).collect();
                (ends, cut.moved.first().map(|m| m.by), why)
            })
        };
        let free = |net: &NurbsSurface<3>, end| {
            ask(net, end, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let line = strip(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0], &[0.0, 10.0, 20.0, 11.0]);
        assert_eq!(free(&line, 1.0), (Some(1.0), Some(0.0), vec![]));
        // the face itself folds
        assert_eq!(free(&line, 2.5), (None, None, vec![MarginFold::StillFolds]));
        assert_eq!(free(&line, 3.0), (None, None, vec![MarginFold::NotCut]));
        // one span, cut inside it: its uses say nothing of how near they are, so the move of the
        // net can be put on no record
        let span = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let cubic = strip(3, &span, &[0.0, 10.0, 20.0, 5.0]);
        assert_eq!(free(&cubic, 0.3), (None, None, vec![MarginFold::NotCut]));

        let stop = Stop::new();
        stop.set();
        let said = ask(&line, 1.0, &mut Budget::unlimited(), &stop);
        assert!(matches!(said, Err(crate::OffsetError::Stopped)), "{said:?}");
        let said = ask(&line, 1.0, &mut Budget::new(3), &Stop::new());
        assert!(
            matches!(said, Err(crate::OffsetError::Exhausted)),
            "{said:?}"
        );
    }

    /// The part of a folding net, a cut inside its one span, whose uses each state `1e-7`.
    fn folding_part() -> (Brep, FaceId, Surface) {
        use scx_num::cert::{Basis, Recorded};

        let span = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let whole = strip(3, &span, &[0.0, 10.0, 20.0, 5.0]);
        let part = Extent2d::from_bounds(0.0, 0.0, 0.3, 1.0).unwrap();
        let sheet = part_of(whole.clone(), part);
        let id = sheet.faces().next().unwrap().id();
        let whole = Surface::Nurbs(Arc::new(whole));
        let mut d = sheet.into_draft();
        d.edit_face(id, |f| {
            f.surface = whole.clone();
            for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.bound = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(1e-7)).unwrap(),
                    basis: Basis::Measured,
                }));
            }
        })
        .unwrap();
        (d.finish(&Document::default()).unwrap().0, id, whole)
    }

    /// Row PF13824: a face that goes on past the end of a net that turns back on its last 2e-8. The
    /// span before that runs on over it, and what the uses state grows by how far the two nets part
    /// where the face reads them, past the end too, several times as far as on the net itself.
    /// (The sheet stands for the face a join wrote.)
    #[test]
    fn a_face_past_a_sliver_states_how_far_the_run_on_moves_it_there() {
        use scx_num::cert::{Basis, Recorded};

        let end = 1.0 + 2.0e-8;
        let (out, back) = (1.0e-7, -1.0e-7);
        let points = [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 1.0],
            [2.0 + out, 1.0 + out],
            [2.0 + back, 1.0 + back],
        ];
        let points = (points.iter())
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let short = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, end, end, end]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let far = end + 2.0e-8;
        let part = Extent2d::from_bounds(0.0, 0.0, far, 1.0).unwrap();
        let sheet = part_of(short.extended(part).unwrap(), part);
        let id = sheet.faces().next().unwrap().id();
        let whole = Surface::Nurbs(Arc::new(short.clone()));
        let mut d = sheet.into_draft();
        d.edit_face(id, |f| {
            f.surface = whole.clone();
            for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.bound = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(1e-7)).unwrap(),
                    basis: Basis::Measured,
                }));
            }
        })
        .unwrap();
        let doc = Document::default();
        let sheet = d.finish(&doc).unwrap().0;
        let faces = scx_brep::Changes::default().faces;
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let free = &mut Budget::unlimited();
        let cut = cut_past_folds((&sheet, &faces), &[(id, whole)], free, &cx).unwrap();
        assert_eq!(cut.folding, vec![]);
        let body = cut.body.unwrap();
        let face = body.face(id).unwrap();
        let Surface::Nurbs(net) = face.surface() else {
            panic!("{:?}", face.surface());
        };
        let at = |n: &NurbsSurface<3>| {
            Point3::from_array(
                n.point([far, 0.3], [scx_nurbs::Approach::Above; 2])
                    .unwrap(),
            )
        };
        let off = at(&short).distance(at(net));
        assert!(off > 1.2445e-6, "{off}");
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let stated = u.bound.as_ref().unwrap().acc.length().mm();
            assert!(stated >= 1e-7 + off && stated < 4.0e-6, "{stated}, {off}");
        }
    }

    /// A net fitted for one face and read by two after a split: the piece under a new id is cut inside a
    /// span, and its move alone takes the net past the aim. The report names that piece, not the
    /// one that kept the id. (The sheet stands for the face a join wrote.)
    #[test]
    fn a_cut_piece_of_a_split_face_carries_its_own_move() {
        let doc = Document::default();
        let (sheet, new, whole) = folding_part();
        let old = FaceId::from_raw(new.raw() + 1);
        let mut faces = scx_brep::Changes::default().faces;
        faces.split.push(scx_brep::Split {
            from: old,
            pieces: vec![old, new],
        });
        let nets = [(old, whole)];
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let cut = cut_past_folds((&sheet, &faces), &nets, &mut Budget::unlimited(), &cx).unwrap();
        let [m] = cut.moved[..] else {
            panic!("{:?} {:?}", cut.moved, cut.folding);
        };
        assert_eq!((m.source, m.face), (old, new));
        assert!(m.by > 0.0 && m.by < 1e-12, "{}", m.by);
        let body = cut.body.unwrap();
        let past = |bound: f64, aim: f64| {
            fits_past(&[(old, bound)], (&body, &faces), &nets, &cut.moved, aim)
        };
        let (bound, aim) = (1e-6 - 0.5 * m.by, 1e-6);
        let said = past(bound, aim);
        assert!(
            matches!(said[..], [(f, b)] if f == new && b >= bound + m.by && b < aim + m.by),
            "{said:?}"
        );
        // well below the aim nothing is said
        assert_eq!(past(0.5e-6, aim), vec![]);
    }

    /// Two faces on one net that a join takes into one: the net is cut once and its move charged to
    /// each use once, and the face is reported once, at the larger bound with the move, whichever
    /// source comes first.
    #[test]
    fn two_sources_in_one_face_are_cut_once_and_reported_at_the_larger_bound() {
        let doc = Document::default();
        let (sheet, face, whole) = folding_part();
        let gone = FaceId::from_raw(face.raw() + 1);
        let mut faces = scx_brep::Changes::default().faces;
        faces.merged.push(scx_brep::Merge {
            survivor: face,
            absorbed: vec![gone],
            taken: vec![],
        });
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let cut = |sources: &[FaceId]| {
            let nets: Vec<_> = sources.iter().map(|&f| (f, whole.clone())).collect();
            let free = &mut Budget::unlimited();
            let cut = cut_past_folds((&sheet, &faces), &nets, free, &cx).unwrap();
            assert_eq!(cut.folding.len(), 0, "{:?}", cut.folding);
            (cut, nets)
        };
        let stated = |b: &Brep| -> Vec<f64> {
            let f = b.face(face).unwrap();
            let bounds = f.record().loops.iter().flat_map(|l| &l.uses);
            let bounds = bounds.map(|u| u.bound.as_ref().unwrap().acc.length().mm());
            bounds.collect()
        };
        let one = cut(&[face]).0;
        let by = one.moved[0].by;
        assert!(by > 0.0);
        let once = stated(one.body.as_ref().unwrap());
        assert!(once.iter().all(|&b| b >= 1e-7 + by), "{once:?}");
        for sources in [[face, gone], [gone, face]] {
            let (two, nets) = cut(&sources);
            let body = two.body.unwrap();
            assert_eq!(stated(&body), once, "charged once");
            assert_eq!(
                two.moved
                    .iter()
                    .map(|m| (m.source, m.face, m.by))
                    .collect::<Vec<_>>(),
                sources.map(|s| (s, face, by))
            );
            for bounds in [[2e-6, 3e-6], [3e-6, 2e-6]] {
                let fitted = [(sources[0], bounds[0]), (sources[1], bounds[1])];
                let said = fits_past(&fitted, (&body, &faces), &nets, &two.moved, 1e-6);
                assert_eq!(said, vec![(face, (3e-6 + by).next_up())]);
            }
        }
    }
}
