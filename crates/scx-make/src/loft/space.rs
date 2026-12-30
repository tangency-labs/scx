// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, with tangency-labs/solidcore#23617 (pin
// d0ca331962: `SpaceRailSection`, `loft_rails_space`, `anchor_rail_to_curves`,
// `closest_on_section` and the space branch of `anchor_rails`; and solidcore-ops'
// `segment_segment_closest`).
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: a section is one open curve (a caller joins its pieces first, as for
// `sweep_two_rails`), so the result is the sheet the pin's application makes of 3D sections
// (`cap` off); the sections' parameters are the loft's chord lengths, not the mean distance
// between the curves' starts; the nearest point on a section is the certified inversion,
// not a sampled search; the golden-section search reuses one end each step; the stations,
// their maps and their certificate are the rail loft's ([`Railed`], MK10's loop). Errors are
// typed. Closed sections (`opts.closed`, read here from the sections) give a tube, capped on
// request (`opts.cap`, [`SpaceEnds`]); its seam is moved clear of the rails before the rounds,
// where the pin bounds a rail's span across the seam on the uv chord straight across. Not
// ported: the pin's `arc_nurbs` (an arc is built exactly where it is drawn).

//! [`loft_rails_space`]: a sheet lofted through open sections held to guide rails, where a
//! section need not lie in a plane (a 3D sketch curve), or a tube through closed ones,
//! capped into a solid on request.
//!
//! Each section is one curve, all open or all closed (ends within the resolution), its parameter mapped onto `[0, 1]`, given with the plane
//! it lies in or none. The sections are brought to one knot vector, breaks that nearly agree
//! shared by moving their parameter ([`unify_columns`](super::unify_columns); the roundings that
//! moves a section by are counted in the certificate's `through`), and skinned open, at their chord
//! lengths, of degree `min(3, sections - 1)`: the plain loft. A section's normal is its
//! plane's, or for a section in space the plain loft's direction of travel there (the
//! central difference of its rows' middles); each is faced as [`section_normals`](super::rails::section_normals) faces them.
//! A straight section lies in many planes and is drawn on one of them: it is taken on the one that faces along
//! the one rail where it meets it, or along the loft (`met_planes`).
//!
//! A rail meets a planar section where it crosses the plane, the nearest point of the curve
//! within the larger of the resolution and the loft's tolerance (`PF2320`; the pin holds it
//! to the resolution). It meets a section in space at the rail's point nearest the curve:
//! the section is cut into 64 chords and the rail into its knot spans (16 pieces each past
//! degree 1); the spans whose boxes, padded by the tolerance, the longest chord and the
//! span's sag, meet the section's are seeded by the nearest point between the span's chord
//! and the section's, and a golden-section search of 48 steps on the true distance to the
//! curve refines each; the span's ends and the seed are tried too. The nearest within the
//! larger of the resolution and the loft's tolerance is the rail's point there. A rail met
//! farther than the resolution, either way, is held through the section's point and the move
//! reported ([`LoftCertificate::held`](super::LoftCertificate::held)). With any
//! section in space, a rail's parameters at the sections must run one way.
//!
//! From there the loft is the rail loft's ([`loft_rails`](super::loft_rails)): stations on
//! the rails' crossings of planes between the sections' normals, mapped (one or two rails)
//! or warped (three or more) through the rails, and certified by MK10's loop within the
//! tolerance. The sheet is the skin's one face.
//!
//! **A tube** (closed sections, `PF28b`): the stations run round the loop the shorter way
//! (the pin's `interpolate_g`). Before the rounds, the seam is moved, the same way on every
//! section, to where no rail's run between two sections crosses it (a corner of every
//! section in the widest free stretch, else its middle), since the span bound reads a span's
//! nodes straight across the skin's `u`; a rail that stands on it crosses it nowhere. The skin
//! is written as one wall from each of the sections' corners to the next, two where they have
//! none, sharing their seams; with [`SpaceEnds::Capped`], plane caps on the first and last sections' planes close it,
//! the solid facing out whichever way round the sections are drawn and whichever is given first.
//!
//! **Refused**, naming why: fewer than two sections or a rail count outside `1..=16`; open
//! and closed sections mixed, or a section not finite; rails covering the whole loop of a
//! tube; caps asked for open sections or an end section with no plane; two neighbouring sections
//! on top of each other; a rail that misses a section, or whose parameters at the sections
//! turn back; two rails meeting on a section; and the rail loft's refusals for its stations.

use scx_brep::op::{Cx, Warning};
use std::sync::Arc;

use scx_curve::{Curve, CurveError, Foot};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::Param;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::{Edge, grid_parameters};
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{Net, ParamAxis};

use scx_brep::FaceId;
use scx_nurbs_surface::NurbsSurface;

use super::along_rail::AlongRail;
use super::build::{LoftCertificate, LoftEnd, creases, skin_between};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::grid::{Cap, Cells, Flat, Grid, Points, cap_face, finish_solid};
use super::guide::{
    Around, Rounds, Start, WireAt, any_lean, check_tolerance, paid, pay, rail_corners, rounds,
    smooth_corners, turned_sections, turned_skin, wide_step,
};
use super::held::HeldSections;
use super::rail_turns::{Along, COARSE};
use super::rails::{
    Anchor, MAX_RAILS, Met, Parts, Railed, Reach, centroid, centroid_by, direction_at, in_slab,
    loft_side, may_straddle, met_on, normals_faced, one_way, owe_choices, slab_between,
};
use super::rolled::Rolled;
use super::runs::{Unified, unify_column};
use super::sheet::ring_area;
use super::slab::At;
use super::two_rails::{sheet, unit};
use super::warp::{WARP_SPANS, point_at, points_of, refine};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::MakeError;
use crate::sweep::RailFit;
use crate::sweep::rail::{Meeting, Rail, RailFault, meeting_at};

/// A section of [`loft_rails_space`]: one open curve, and the plane it lies in, if it does.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveSection {
    /// The curve, a clamped NURBS curve.
    pub curve: NurbsCurve<3>,
    /// A point of its plane and the plane's normal; `None` for a curve in space.
    pub plane: Option<(Point3, UnitVec3)>,
}

/// Chords a section in space is cut into to seed a rail's nearest point (the pin's).
const SECTION_CHORDS: usize = 64;
/// Pieces each knot span of a curved rail is cut into (the pin's).
const RAIL_PIECES: usize = 16;
/// Steps of the golden-section search (the pin's).
const GOLDEN_STEPS: usize = 48;
/// `1 / phi`.
const GOLDEN: f64 = 0.618_033_988_749_894_9;

/// The sheet lofted through `sections` (two or more, all open), or the tube through them (all
/// closed) ended by `ends`, held to `rails` (1 to [`MAX_RAILS`] clamped NURBS curves, each
/// passing through every section) within `tolerance`, the stations sized by `fit` for one or
/// two rails (the [module](self)'s construction).
///
/// The work is [`loft_rails`](super::loft_rails)'s, with per rail and section in space a
/// chord test per rail piece and section chord, and a golden-section search of 48 steps, each
/// a certified inversion onto the section, per rail piece near the section.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: the refusals the [module](self) names,
/// [`loft_guided`](super::loft_guided)'s, and the sheet's constructor's.
pub fn loft_rails_space(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    ends: SpaceEnds,
    cx: &mut Cx<'_>,
) -> Result<Made<SpaceLoft>, MakeError> {
    let mut budget = cx.budget();
    let doc = *cx.doc;
    let made = held(sections, rails, fit, tolerance, ends, cx, &mut budget).and_then(
        |(done, shape, choices, warnings)| {
            let mut made = if let Shape::Closed(caps) = shape {
                tube(done, caps, cx)?
            } else {
                let Made { body, faces } = sheet(done, doc)?;
                Made {
                    body,
                    faces: SpaceLoft {
                        skin: SpaceSkin::Sheet(faces.face),
                        certificate: faces.certificate,
                        warnings: Vec::new(),
                    },
                }
            };
            made.faces.warnings = warnings;
            // the choices its stations were built on are the finished sheet's or tube's debt
            owe_choices(&choices, &mut made.body, cx);
            Ok(made)
        },
    );
    cx.scratch.note_charged(budget.used());
    made
}

/// What [`loft_rails_space`] made: its faces, a sheet or a tube as its sections are open or
/// closed, and how it was made and proved.
#[derive(Debug, Clone, PartialEq)]
pub struct SpaceLoft {
    /// Its faces.
    pub skin: SpaceSkin,
    /// How it was made and proved.
    pub certificate: LoftCertificate,
    /// The sections along one rail that may stand across a corner of it, run through smooth
    /// ([`SectionMayStraddleCorner`](scx_brep::op::WarningKind::SectionMayStraddleCorner)).
    pub warnings: Vec<Warning>,
}

/// How [`loft_rails_space`] ends at its first and last sections (the pin's
/// `RailLoftOptions::cap`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpaceEnds {
    /// Open: a sheet, or a tube with no caps.
    Open,
    /// Capped by the planes of its first and last sections, which must be closed and name a
    /// plane: a solid.
    Capped,
}

/// The faces of a [`SpaceLoft`].
#[derive(Debug, Clone, PartialEq)]
pub enum SpaceSkin {
    /// Through open sections: the skin's one face, rail 0 guiding its `u` as drawn.
    Sheet(FaceId),
    /// Through closed sections (`PF28b`): the open tube's walls round the sections, sharing
    /// their seams, with no caps: one from each corner of the sections to the next, two where
    /// they have none.
    Tube(Vec<FaceId>),
    /// Through closed sections, [`SpaceEnds::Capped`]: the tube's walls and the plane caps on
    /// its first and last sections, a solid.
    Solid {
        /// The walls round the sections.
        walls: Vec<FaceId>,
        /// The caps on the first section and the last.
        ends: [FaceId; 2],
    },
}

/// What [`held`] found the sections to be.
enum Shape {
    /// Open sections: a sheet.
    Open,
    /// Closed sections: a tube, with its caps if asked for.
    Closed(Option<[Cap; 2]>),
}

/// The walls of `done`'s skin closed round its sections, cut where the skin creases (a corner of
/// the sections, [`creases`]: a wall runs smooth from one to the next, PF7610), at the middle of
/// its `u` where it creases nowhere, with the plane `caps` on its first and last rows if given (a solid, its walls facing out whichever
/// way round the sections are drawn, as the closed planar
/// loft's [`Plan::body`](super::build::Plan::body)); every span is proved within the
/// tolerance.
fn tube(
    done: Rounds,
    caps: Option<[Cap; 2]>,
    cx: &mut Cx<'_>,
) -> Result<Made<SpaceLoft>, MakeError> {
    // The walls of a solid face out of it: where the first section goes round clockwise about the
    // way the loft leaves it (its cap faces against that way), the skin is turned over (row
    // PF7735), so either order of the sections gives the one solid. The way round is read off
    // points of the section; the finished body's own check still proves that its faces face out.
    let turned = match &caps {
        Some([first, _]) => {
            let row = done
                .skinned
                .surface
                .iso(ParamAxis::V, done.skinned.surface.domain().y_min())
                .map_err(LoftError::from)?;
            let (_, _, area) = ring_area(core::iter::once(&row))?;
            (area.dot(first.out) > 0.0).then(|| done.skinned.surface.reversed(ParamAxis::U))
        }
        None => None,
    };
    let over = turned.is_some();
    let skin = turned.as_ref().unwrap_or(&done.skinned.surface);
    let dom = skin.domain();
    let (mut us, owed) = creases(skin, (dom.x_min(), dom.x_max()));
    if let Some(owed) = owed {
        cx.scratch.owe(owed, None);
    }
    if us.is_empty() {
        us.push(0.5 * (dom.x_min() + dom.x_max()));
    }
    us.insert(0, dom.x_min());
    us.push(dom.x_max());
    let mut asm = match caps {
        Some(_) => Assembly::new(cx.doc)?,
        None => Assembly::one_sheet(cx.doc)?,
    };
    let vs: Vec<f64> = core::iter::once(dom.y_min())
        .chain(done.corners.iter().copied())
        .chain(core::iter::once(dom.y_max()))
        .collect();
    let Cells {
        faces: mut walls,
        rows,
        ..
    } = Grid {
        skin,
        us: &us,
        vs: &vs,
        round: true,
        across: false,
        shift: 0,
        points: Points {
            rows: [None, None],
            columns: [None, None],
            inner: Vec::new(),
        },
        flat: Flat::Skin,
        own_length: &[],
    }
    .write(&mut asm, cx)?;
    if over {
        // in the order the sections are drawn
        walls.reverse();
    }
    let ends = match caps {
        Some([first, last]) => Some([
            cap_face(&mut asm, first, false, &[&rows[0]])?,
            cap_face(&mut asm, last, true, &[&rows[1]])?,
        ]),
        None => None,
    };
    let body = finish_solid(asm)?;
    let mut spans = done.spans;
    if over {
        // `S'(-u, v) = S(u, v)`, exactly: the same points and distances, so each bound holds at the
        // nodes named on the skin the walls lie on
        for node in spans.iter_mut().flat_map(|s| &mut s.nodes) {
            node.uv.x = -node.uv.x;
        }
    }
    let skin = match ends {
        Some(ends) => SpaceSkin::Solid { walls, ends },
        None => SpaceSkin::Tube(walls),
    };
    Ok(Made {
        body,
        faces: SpaceLoft {
            skin,
            certificate: LoftCertificate {
                through: done.skinned.through,
                wires: done.wires,
                spans,
                held: done.held,
                limited: None,
            },
            warnings: Vec::new(),
        },
    })
}

/// The held rounds of [`loft_rails_space`] under the caller's `budget`, and the [`Shape`]:
/// open or closed sections (the first one's ends within the resolution; every other alike),
/// and for [`SpaceEnds::Capped`] the caps; and the sampled choices its stations
/// were built on ([`Railed::choices`]), which the finished result owes (PF5455).
#[allow(clippy::too_many_arguments)]
fn held(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    ends: SpaceEnds,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Rounds, Shape, Vec<Owed>, Vec<Warning>), MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let refused = |r| LoftError::Refused(r);
    if sections.len() < 2 {
        return Err(refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        })
        .into());
    }
    if !(1..=MAX_RAILS).contains(&rails.len()) {
        return Err(refused(LoftRefusal::Rails { count: rails.len() }).into());
    }
    check_tolerance(tolerance, *doc)?;
    let res = doc.resolution().zone().mm();
    let mut curves = Vec::with_capacity(sections.len());
    let mut closed = false;
    for (section, s) in sections.iter().enumerate() {
        let finite = points_of(&s.curve).iter().all(|p| p.is_finite())
            && s.curve
                .weights()
                .is_none_or(|w| w.iter().all(|&w| w.is_finite() && w > 0.0))
            && s.plane.is_none_or(|(o, _)| o.is_finite());
        if !finite {
            return Err(refused(LoftRefusal::NotFinite { section }).into());
        }
        let c = unit(&s.curve)?;
        let shut = point_at(&c, 0.0)?.distance(point_at(&c, 1.0)?) <= res;
        if section == 0 {
            closed = shut;
        } else if shut != closed {
            return Err(refused(LoftRefusal::Mixed { section }).into());
        }
        curves.push(c);
    }
    // The corners of sections drawn alike but scaled (squares at chord-length knots) come out a
    // rounding apart, and kept as two knots they would cut a wall that wide between them
    // (PF7529). Shared as the pin shares them before its rails (`unified`): by a curve's
    // parameter, its spans apart. How far that moves a section, roundings of it, goes into the
    // certificate (`through`).
    // perf: only for sections not already on one knot vector: their lengths, and each knot's
    // removal tried once.
    let Unified { mut curves, moved } = unify_column(&curves)?;
    if ends == SpaceEnds::Capped {
        let last = sections.len() - 1;
        let no_cap = [0, last]
            .into_iter()
            .find(|&k| !closed || sections.get(k).is_none_or(|s| s.plane.is_none()));
        if let Some(section) = no_cap {
            return Err(refused(LoftRefusal::NoCap { section }).into());
        }
    }
    for (section, w) in curves.windows(2).enumerate() {
        let [a, b] = w else { continue };
        if a.points().len() == b.points().len()
            && points_of(a)
                .iter()
                .zip(points_of(b))
                .all(|(p, q)| p.distance(q) <= res)
        {
            return Err(refused(LoftRefusal::SectionsTogether {
                section: section + 1,
            })
            .into());
        }
    }
    let mut compatible = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
    if rails.len() >= 3 {
        compatible = refine(&compatible, WARP_SPANS.max(rails.len()))?;
    }
    let v = parameters(&compatible)?;
    let skin_of = |wires: &CompatibleCurves<3>,
                   v: &[f64],
                   corners: &[usize]|
     -> Result<Skinned<3>, LoftError> {
        if !corners.is_empty() {
            return skin_between(
                [None, None],
                [LoftEnd::Free; 2],
                [None, None],
                wires,
                v,
                corners,
                res,
            );
        }
        let degree = wires.count().saturating_sub(1).min(3);
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        Ok(skin(wires, v, degree, &open)?)
    };
    let plain = skin_of(&compatible, &v, &[])?.surface;
    let on_curves: Vec<Curve> = curves
        .iter()
        .map(|c| Curve::Nurbs(Arc::new(c.clone())))
        .collect();
    let crossed: Vec<Rail> = rails
        .iter()
        .map(|r| Rail::Nurbs(Arc::new(r.clone())))
        .collect();
    let (drawn, faced) = met_planes(
        sections,
        &curves,
        &on_curves,
        &crossed,
        tolerance.length().mm(),
        res,
        budget,
        stop,
    )?;
    let planes: Vec<Option<Vec3>> = drawn.iter().map(|p| p.map(|(_, n)| n)).collect();
    let normals = normals_faced(&planes, &faced, |k| direction_at(&plain, &v, k))?;
    let mut planes = planes;
    let mut normals = normals;
    let any_space = sections.iter().any(|s| s.plane.is_none());
    let reach = Reach::new(res, tolerance);
    let mut anchors = Vec::with_capacity(rails.len());
    let mut held = Vec::new();
    for (rail, (r, crossing)) in rails.iter().zip(&crossed).enumerate() {
        let mut per: Vec<Anchor> = Vec::with_capacity(sections.len());
        let mut order: Vec<Met> = Vec::with_capacity(sections.len());
        for (section, ((drawn, on), (c, n))) in drawn
            .iter()
            .zip(&on_curves)
            .zip(curves.iter().zip(&normals))
            .enumerate()
        {
            // A planar section is met where the rail crosses its plane, or at the end of its
            // run along the plane that lies on the section; one in space where the rail passes
            // nearest; either within the reach.
            let (hit, met) = if let Some((origin, _)) = *drawn {
                let unit = n
                    .normalized()
                    .ok_or_else(|| refused(LoftRefusal::StepInPlane))?;
                let crossing_refused = |fault| {
                    refused(LoftRefusal::RailCrossing {
                        rail,
                        at: WireAt::Section(section),
                        fault,
                    })
                };
                match meeting_at(crossing, origin, unit, res).map_err(crossing_refused)? {
                    Meeting::Crosses(t, point) => {
                        let foot = nearest(on, point, budget, stop)?;
                        (Hit { t, point, foot }, Met::once(t))
                    }
                    Meeting::Several { meets, lies } => {
                        let beside = |k: usize| curves.get(k).map(|c| point_at(c, 0.5));
                        let prev = section.checked_sub(1).and_then(beside).transpose()?;
                        let next = beside(section + 1).transpose()?;
                        let side = loft_side(prev, next, origin, unit);
                        let distance = |q| {
                            let foot = nearest(on, q, budget, stop)?;
                            Ok::<_, LoftError>((foot.distance, foot))
                        };
                        let twice = || crossing_refused(RailFault::Twice);
                        let (t, point, foot) = met_on(&meets, reach.within, side, distance, twice)?;
                        (Hit { t, point, foot }, Met::of(t, &meets, lies))
                    }
                }
            } else {
                let hit = space_hit(r, on, c, reach.within, budget, stop)?;
                // A rail that passes no nearer a section in space than the reach does not
                // reach it (the pin's `rail_curve_hit` finding no meeting: "a guide rail does
                // not reach section"), not a crossing off it: such a section has no plane to
                // cross.
                if hit
                    .foot
                    .distance
                    .partial_cmp(&reach.within)
                    .is_none_or(core::cmp::Ordering::is_gt)
                {
                    return Err(refused(LoftRefusal::RailCrossing {
                        rail,
                        at: WireAt::Section(section),
                        fault: RailFault::Short,
                    })
                    .into());
                }
                let met = Met::once(hit.t);
                (hit, met)
            };
            // The rail keeps to the slab between this section and the one before.
            if let (Some(i), Some(a)) = (section.checked_sub(1), order.last()) {
                slab_between(i, a, &met).map_err(|a| a.refusal(rail))?;
            }
            order.push(met);
            let foot = if closed {
                on_seam(c, &hit, res)?
            } else {
                hit.foot
            };
            held.extend(reach.meet(rail, section, foot.distance)?);
            per.push(Anchor {
                t: hit.t,
                u: foot.at,
                on: foot.point,
                nudge: foot.point - hit.point,
            });
        }
        // The meetings run one way along the rail (with a section in space strictly, as
        // before).
        one_way(&order, any_space).map_err(|a| a.refusal(rail))?;
        anchors.push(per);
    }
    // A tube's seam is moved, the same way on every section, to where no rail's run between
    // two sections crosses it: the span bound reads a node's `u` straight across the skin.
    let mut plain = plain;
    if closed && let Some(s) = clear_seam(&anchors, compatible.knot_vector())? {
        compatible = seam_at(&compatible, s, res)?;
        plain = skin_of(&compatible, &v, &[])?.surface;
        for a in anchors.iter_mut().flatten() {
            a.u = (a.u - s).rem_euclid(1.0);
        }
    }
    // Where the one rail turns between two sections, sections are laid in ([`rail_turns`](super::rail_turns)).
    let mut v = v;
    let mut rows = None;
    if let ([rail], [per]) = (rails, anchors.as_mut_slice()) {
        let met: Vec<f64> = per.iter().map(|a| a.t).collect();
        let tol = tolerance.length().mm();
        if any_lean(&normals) {
            let middles = middles(&curves, budget, stop)?;
            if let Some(refusal) = wide_step(rail, &met, &normals, &middles, tol, budget, stop)? {
                return Err(LoftError::Refused(refusal).into());
            }
        }
        rows = Along {
            rail,
            met: &met,
            planes: &planes,
            curves: &compatible,
            tol,
            res,
            up: None,
        }
        .rows(budget, stop)?;
        if let Some(found) = &rows {
            compatible = found.curves(&compatible)?;
            for (k, laid) in found.laid() {
                let c = compatible
                    .curve(*k)
                    .ok_or(LoftError::Defect(LoftDefect::Matching))?;
                let point = point_at(rail, laid.t)?;
                let foot = nearest(&Curve::Nurbs(Arc::new(c.clone())), point, budget, stop)?;
                let hit = Hit {
                    t: laid.t,
                    point,
                    foot,
                };
                let foot = if closed {
                    on_seam(&c, &hit, res)?
                } else {
                    foot
                };
                reach.meet(0, *k, foot.distance)?;
                let k = (*k).min(per.len());
                per.insert(
                    k,
                    Anchor {
                        t: laid.t,
                        u: foot.at,
                        on: foot.point,
                        nudge: foot.point - point,
                    },
                );
                planes.insert(k, Some(laid.normal));
                normals.insert(k, laid.normal);
                curves.insert(k, c);
            }
            v = parameters(&compatible)?;
            plain = skin_of(&compatible, &v, &[])?.surface;
        }
    }
    let through = |e: LoftError| match &rows {
        Some(rows) => rows.named(e),
        None => e,
    };
    // A tube turns a corner where a rail does, and so do its plain rows ([`guide`](super::guide)). Those of a
    // sheet that goes round with its one rail do too, though its one face runs smooth through the stations
    // beside the corner: smooth themselves, they bow the straight runs up to it.
    let turns = closed || (rails.len() == 1 && any_lean(&normals));
    let mut shares = Vec::new();
    let mut warnings = Vec::new();
    if turns {
        let met = |rail: usize, k: usize| anchors.get(rail)?.get(k).map(|a: &Anchor| a.t);
        let tol = tolerance.length().mm();
        shares = turned_sections(rails, rows.as_ref(), v.len(), met, tol, budget, stop)?;
        if let ([rail], [met]) = (rails, anchors.as_slice()) {
            let met: Vec<f64> = met.iter().map(|a| a.t).collect();
            if any_lean(&normals) {
                let middles = middles(&curves, budget, stop)?;
                let turned: Vec<usize> = shares.iter().map(|&(k, _)| k).collect();
                let shown = if rows.is_some() { COARSE * tol } else { tol };
                let smooth = smooth_corners(
                    rail, &met, &normals, &middles, &turned, tol, shown, budget, stop,
                )?;
                let named = smooth.into_iter().filter_map(|k| match &rows {
                    Some(rows) => rows.section(k),
                    None => Some(k),
                });
                warnings.extend(named.map(may_straddle));
            }
        }
        if !shares.is_empty() {
            plain = turned_skin(&compatible, &v, &shares, budget, stop)?.surface;
        }
    }
    // Equal neighbours keep their shape between them ([`held`](super::held)).
    let legs = rows.as_ref().map_or(Vec::new(), |r| r.legs().to_vec());
    let keeps = HeldSections::of(&compatible, &v, &shares, &legs, budget, stop)?;
    if let Some(keeps) = &keeps {
        plain = keeps.plain(&compatible, &v, budget, stop)?.surface;
    }
    let corners = match (rails, anchors.as_slice()) {
        ([rail], [met]) if turns => {
            let met: Vec<f64> = met.iter().map(|a| a.t).collect();
            rail_corners(
                rail,
                rows.as_ref(),
                &met,
                tolerance.length().mm(),
                budget,
                stop,
            )?
        }
        _ => Vec::new(),
    };
    let lay = |curves: &CompatibleCurves<3>, _: &Rolled| -> Result<At, LoftError> {
        let v = parameters(curves)?;
        let skin = skin_of(curves, &v, &[])?;
        Ok((v, skin, None))
    };
    let guides = Railed::of(
        Parts {
            drawn: planes.iter().map(Option::is_some).collect(),
            corners,
            turned: (rows.is_some() || !closed).then(|| shares.clone()),
            legs,
            rails,
            crossed,
            plain,
            v: v.clone(),
            normals,
            anchors,
            fit,
            pieces: 1,
            closed,
            sections: v.len(),
            res,
            within: reach.within,
            held,
            free: true,
        },
        &compatible,
        &lay,
        budget,
        stop,
    )
    .map_err(through)?;
    let count = v.len();
    let mut start = Vec::with_capacity(count);
    for (k, &vk) in v.iter().enumerate() {
        let curve = compatible
            .curve(k)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let place = if k + 1 == count {
            (k.saturating_sub(1), 1.0)
        } else {
            (k, 0.0)
        };
        start.push(Start {
            curve,
            place,
            v: vk,
        });
    }
    let around = if closed {
        Around::Closed { creases: true }
    } else {
        Around::Open
    };
    let skin = |wires: &CompatibleCurves<3>,
                v: &[f64],
                corners: &[usize],
                places: &[(usize, f64)],
                budget: &mut Budget,
                stop: &Stop| {
        if let Some(keeps) = &keeps
            && let Some(skin) = keeps.skin(wires, v, corners, places, res, budget, stop)?
        {
            return Ok(skin);
        }
        skin_of(wires, v, corners)
    };
    let mut done =
        rounds(start, 1.0, &guides, tolerance, &skin, around, budget, stop).map_err(through)?;
    if let Some(rows) = &rows {
        let given = |k: usize| rows.section(k).is_some();
        done.sections = core::mem::take(&mut done.sections)
            .into_iter()
            .enumerate()
            .filter_map(|(k, v)| given(k).then_some(v))
            .collect();
        done.held.retain_mut(|h| {
            let section = rows.section(h.section);
            h.section = section.unwrap_or(h.section);
            section.is_some()
        });
    }
    if moved > 0.0 {
        done.skinned.through = (done.skinned.through + moved).next_up();
    }
    let shape = match (closed, ends) {
        (false, _) => Shape::Open,
        (true, SpaceEnds::Open) => Shape::Closed(None),
        (true, SpaceEnds::Capped) => {
            Shape::Closed(Some(caps(sections, &done.skinned.surface, &done.sections)?))
        }
    };
    Ok((done, shape, guides.choices(), warnings))
}

/// The pin's floor on the length of a unit facing turned square to a straight section's line
/// (SolidCraft's `section_planes`): at or under it the facing runs along the line and gives
/// no plane.
const SQUARE_TO_LINE: f64 = 1e-6;

/// A point and the normal of each section's plane, `None` for one in space.
type MetPlanes = Vec<Option<(Point3, Vec3)>>;

/// The planes the rails meet `sections` in (SolidCraft's `section_planes`, #4056), as a
/// point and a normal, `None` for a section in space. A section whose curve lies along one
/// line (within `tol`, [`Curve::line_within`]) lies in every plane through that line, so the
/// plane it was drawn in says nothing about the loft (it may hold a rail, which then never
/// crosses it): it takes the plane through its line (the chord between its ends, which a
/// section straight only within `tol` bows off; the pin's goes through its middle, which
/// agrees for a true line, PF3557; moved to the deepest foot on the section of a rail end past
/// the chord on the loft's side, [`past_chord`]). With one rail it faces along the rail where it meets it
/// ([`AlongRail::faces`], tangency-labs/scx#3217). With more, or where the one rail runs almost along the
/// section, it faces most nearly as the nearest section with a plane that is not straight faces, or along the
/// loft (to the next section's middle, the last from the one before) when there is none. A curved section's
/// curve fixes its plane, which is kept as drawn; so is a straight one's where no facing
/// turns square to its line past [`SQUARE_TO_LINE`]. A rail that runs in the plane taken is
/// met at the end of its run on the section ([`meeting_at`], PF3556).
/// With each plane, whether the rail says which way it faces: its normal goes on along the loft then.
///
/// A straight section keeps its drawn plane instead where the rails met on the turned plane
/// leave the slab between it and a section beside it, and met on the drawn plane do not
/// ([`Beside::keeps_to_slab`], the test [`in_slab`] puts to every rail once the planes are taken,
/// ld-review-2 G2). A rail met on the section's plane but meeting it again before the next
/// section (depart-review-1 F3: a sheer flaring forward of a straight bow, behind the turned
/// plane and back across it), or running along it off the section, cannot be held by any
/// station of scx's, each a plane cut of the sheet between the two sections' planes. The pin's
/// sheet swings behind the bow instead. Each straight section is decided in order, against the
/// planes taken for the sections before it and the turned (else drawn) planes of those after;
/// once, from the geometry, before the rails are met; not a retry.
///
/// `curves` are the sections' curves on `[0, 1]`, `on` the same as [`Curve`]s; `rails` the
/// rails as crossed, `res` the document's resolution ([`meeting_at`]), `tol` the loft's
/// tolerance.
#[allow(clippy::too_many_arguments)]
fn met_planes(
    sections: &[CurveSection],
    curves: &[NurbsCurve<3>],
    on: &[Curve],
    rails: &[Rail],
    tol: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(MetPlanes, Vec<bool>), LoftError> {
    let lines: Vec<Option<(Point3, Vec3)>> = on
        .iter()
        .zip(curves)
        .map(|(c, n)| c.line_within(n.domain(), tol))
        .collect();
    let has_plane = |j: usize| sections.get(j).is_some_and(|s| s.plane.is_some());
    let curved = |j: usize| lines.get(j).is_some_and(Option::is_none) && has_plane(j);
    let middle = |j: usize| -> Result<Option<Point3>, LoftError> {
        let Some(c) = curves.get(j) else {
            return Ok(None);
        };
        // A section of no length is its one point (the pin's `centroid`).
        let pts = points_of(c);
        match pts.first() {
            Some(&p) if pts.iter().all(|&q| q == p) => Ok(Some(p)),
            _ => centroid(c, j).map(Some),
        }
    };
    let within = res.max(tol);
    let to = Beside {
        curves,
        on,
        rails,
        within,
        res,
    };
    let mut one = match rails {
        [Rail::Nurbs(rail)] => Some(AlongRail::new(rail, curves, on, within, res)),
        _ => None,
    };
    let mut faced = vec![false; sections.len()];
    // Each section's plane, a straight one's turned (`met`), and the drawn plane of each that
    // turned it (`redrawn`).
    let mut redrawn = Vec::with_capacity(sections.len());
    let mut met = Vec::with_capacity(sections.len());
    for (i, s) in sections.iter().enumerate() {
        let Some((origin, normal)) = s.plane else {
            met.push(None);
            redrawn.push(None);
            continue;
        };
        let drawn = Some((origin, normal.as_vec()));
        let Some((chord, d)) = lines.get(i).copied().flatten() else {
            met.push(drawn);
            redrawn.push(None);
            continue;
        };
        let mid = middle(i)?.unwrap_or(origin);
        let nearest = (1..sections.len())
            .flat_map(|k| [i.checked_sub(k), Some(i + k)])
            .flatten()
            .find(|&j| curved(j));
        let facing = nearest
            .and_then(|j| sections.get(j))
            .and_then(|s| s.plane)
            .map(|(_, n)| n.as_vec());
        let along = match middle(i + 1)? {
            Some(q) => Some(q - mid),
            None => match i.checked_sub(1) {
                Some(j) => middle(j)?.map(|q| mid - q),
                None => None,
            },
        };
        let by_rail = match &mut one {
            Some(rail) => rail.faces(i, d, budget, stop)?,
            None => None,
        };
        if let Some(faced) = faced.get_mut(i) {
            *faced = by_rail.is_some();
        }
        // The first way to face that is not along the line itself, turned square to it.
        let square = by_rail.or_else(|| {
            [facing, along]
                .into_iter()
                .flatten()
                .filter_map(|r| r.normalized().map(UnitVec3::as_vec))
                .map(|r| r - d * r.dot(d))
                .find(|n| n.length() > SQUARE_TO_LINE)
        });
        // The plane holds the chord (the section's ends, exactly), not the middle: a
        // section straight only within `tol` has its middle off the chord, and a plane
        // through it can miss a rail's end at the section's end (loft-review-1 R2, PF3557).
        // For a true line the two agree. A rail meeting the section on the loft's side of
        // the chord moves it to the rail's foot on the section (`past_chord`).
        if let Some(n) = square {
            let at = past_chord(i, chord, n, tol, &to, budget, stop)?;
            met.push(Some((at, n)));
            redrawn.push(drawn);
        } else {
            met.push(drawn);
            redrawn.push(None);
        }
    }
    for i in 0..sections.len() {
        let (Some(Some(drawn)), Some(Some(turn))) = (redrawn.get(i).copied(), met.get(i).copied())
        else {
            continue;
        };
        // perf: per straight planar section, each rail met on its turned plane and on the
        // planes beside it (the inversions of `met_on` where a plane is met more than once),
        // and on the drawn plane too where the turned one fails; found again when the rails
        // are met.
        if !to.keeps_to_slab(i, turn, &met, budget, stop)?
            && to.keeps_to_slab(i, drawn, &met, budget, stop)?
            && let Some(m) = met.get_mut(i)
        {
            *m = Some(drawn);
            if let Some(faced) = faced.get_mut(i) {
                *faced = false;
            }
        }
    }
    Ok((met, faced))
}

/// The point the turned plane of the straight section `i` (normal `n`) goes through: its
/// `chord`'s start, or the deepest point of the section on the loft's side of the chord where
/// a rail ending past the chord meets it (PF3557, loft-chord-review-1 F1). A section straight
/// only within the tolerance `tol` bows off its chord; a rail drawn to meet it at a point of a
/// bow bulging toward the loft starts past the chord's plane and never crosses it, so the
/// plane stands at that point instead, and the rail's end lies on it.
///
/// A rail end counts where it lies past the chord by more than the resolution (one within it
/// meets the plane already, [`meeting_at`]) and within the reach of the section
/// ([`Beside::within`], read by one inversion). The plane goes to the end's foot on the
/// section, never to the end itself: an end standing off the section toward the loft (still
/// within reach) would carry the plane off the section, and every other rail, met at the
/// section's ends, would then cross it about the move over the sine of its angle to the plane
/// off the section, past the reach (loft-chord-review-2 F1). The plane so never stands past
/// the section's own crest toward the loft, and a true line (every foot on the chord) never
/// moves. Rails meeting only the section's ends keep the chord. A section between two (the
/// loft on both sides, [`loft_side`]) keeps the chord: the rails run through it.
fn past_chord(
    i: usize,
    chord: Point3,
    n: Vec3,
    tol: f64,
    to: &Beside<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, LoftError> {
    let (Some(unit), Some(section)) = (n.normalized(), to.on.get(i)) else {
        return Ok(chord);
    };
    let beside = |j: usize| to.curves.get(j).map(|c| point_at(c, 0.5));
    let prev = i.checked_sub(1).and_then(beside).transpose()?;
    let next = beside(i + 1).transpose()?;
    let Some(along) = loft_side(prev, next, chord, unit) else {
        return Ok(chord);
    };
    let toward = if along { unit.as_vec() } else { -unit.as_vec() };
    // Every point of the section lies within `tol` of the chord's line (`line_within`) and
    // `n` is square to it, so an end within the reach of the section stands no deeper than
    // `tol + within`: a deeper end (every rail's far end) is not on this section.
    let reach = tol + to.within;
    let mut deepest = to.res;
    let mut moved = false;
    for end in to.rails.iter().filter_map(Rail::ends).flatten() {
        let depth = (end - chord).dot(toward);
        if depth <= deepest || depth > reach {
            continue;
        }
        // perf: one inversion on the section per rail end standing past the chord (or the
        // plane moved so far) by more than the resolution and within `reach` of it; none
        // for rails met at the section's ends (PF3557).
        let foot = nearest(section, end, budget, stop)?;
        let at = (foot.point - chord).dot(toward);
        if foot.distance <= to.within && at > deepest {
            deepest = at;
            moved = true;
        }
    }
    Ok(if moved {
        chord + toward * deepest
    } else {
        chord
    })
}

/// What [`met_planes`] meets the rails with: the sections' `curves` on `[0, 1]` and `on` as
/// [`Curve`]s, the `rails` as crossed, the reach `within` ([`Reach::within`]) and the
/// resolution `res`.
struct Beside<'a> {
    curves: &'a [NurbsCurve<3>],
    on: &'a [Curve],
    rails: &'a [Rail],
    within: f64,
    res: f64,
}

impl Beside<'_> {
    /// Whether every rail, met on section `i` taken on the `plane` (a point and a normal), and
    /// on the sections beside it taken on the planes `met` (each `None` in space, which is not
    /// tested), keeps to the slabs between them ([`in_slab`]); a rail that cannot be met on the
    /// plane does not.
    fn keeps_to_slab(
        &self,
        i: usize,
        plane: (Point3, Vec3),
        met: &[Option<(Point3, Vec3)>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        for r in self.rails {
            let Some(here) = self.meet(r, i, plane, budget, stop)? else {
                return Ok(false);
            };
            let mut row = Vec::with_capacity(3);
            if let Some(j) = i.checked_sub(1)
                && let Some(Some(p)) = met.get(j)
                && let Some(m) = self.meet(r, j, *p, budget, stop)?
            {
                row.push(m);
            }
            row.push(here);
            if let Some(Some(p)) = met.get(i + 1)
                && let Some(m) = self.meet(r, i + 1, *p, budget, stop)?
            {
                row.push(m);
            }
            if in_slab(&row, false).is_err() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Where `rail` meets section `k` taken on the `plane`, as the rails are met once the
    /// planes are taken ([`meeting_at`], [`met_on`]); `None` where it cannot be met so (the
    /// meeting proper then refuses).
    fn meet(
        &self,
        rail: &Rail,
        k: usize,
        (p, n): (Point3, Vec3),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Met>, LoftError> {
        let (Some(unit), Some(section)) = (n.normalized(), self.on.get(k)) else {
            return Ok(None);
        };
        let (meets, lies) = match meeting_at(rail, p, unit, self.res) {
            Err(_) => return Ok(None),
            Ok(Meeting::Crosses(t, _)) => return Ok(Some(Met::once(t))),
            Ok(Meeting::Several { meets, lies }) => (meets, lies),
        };
        let beside = |j: usize| self.curves.get(j).map(|c| point_at(c, 0.5));
        let prev = k.checked_sub(1).and_then(beside).transpose()?;
        let next = beside(k + 1).transpose()?;
        let side = loft_side(prev, next, p, unit);
        // `None` for no one place on the section (`met_on`'s `twice`).
        let distance = |q| match nearest(section, q, budget, stop) {
            Ok(foot) => Ok((foot.distance, ())),
            Err(e) => Err(Some(e)),
        };
        match met_on(&meets, self.within, side, distance, || None) {
            Ok((t, _, ())) => Ok(Some(Met::of(t, &meets, lies))),
            Err(None) => Ok(None),
            Err(Some(e)) => Err(e),
        }
    }
}

/// The caps of a closed loft on the planes of its first and last `sections`, each normal
/// turned out of the solid: against the skin's direction of travel at the first row, along
/// it at the last (the loft's way there, [`direction_at`], read off `skin`, whose sections
/// are at `vs`).
fn caps(
    sections: &[CurveSection],
    skin: &NurbsSurface<3>,
    vs: &[f64],
) -> Result<[Cap; 2], LoftError> {
    let dom = skin.domain();
    let last = sections.len().saturating_sub(1);
    let cap = |k: usize, v: f64, at_end: bool| -> Result<Cap, LoftError> {
        let Some((origin, normal)) = sections.get(k).and_then(|s| s.plane) else {
            return Err(LoftError::Refused(LoftRefusal::NoCap { section: k }));
        };
        let row = skin.iso(ParamAxis::V, v)?;
        let centre = centroid(&row, k.min(last.saturating_sub(1)))?;
        let travel = direction_at(skin, vs, k)?;
        let n = normal.as_vec();
        let ahead = if n.dot(travel) < 0.0 { -n } else { n };
        Ok(Cap {
            origin,
            out: if at_end { ahead } else { -ahead },
            x: point_at(&row, 0.0)? - centre,
        })
    };
    Ok([cap(0, dom.y_min(), false)?, cap(last, dom.y_max(), true)?])
}

/// How far from `0` or `1` a closed section's foot on its seam comes out, by rounding alone.
const ROUNDED: f64 = 16.0 * f64::EPSILON;

/// Where a rail stands on the closed section `c`, given the `hit` nearest it: the section's start,
/// for a foot at either end of its parameter that is that point within `res`, and the distance
/// there from the rail's own point, measured anew. A parameter alone has no size: a side may be
/// drawn in a few roundings of it, so a foot farther off stays where it was met.
fn on_seam(c: &NurbsCurve<3>, hit: &Hit, res: f64) -> Result<Foot, LoftError> {
    let foot = hit.foot;
    if foot.at >= ROUNDED && 1.0 - foot.at >= ROUNDED {
        return Ok(foot);
    }
    let start = point_at(c, 0.0)?;
    if start.distance(foot.point) > res {
        return Ok(foot);
    }
    Ok(Foot {
        at: 0.0,
        point: start,
        distance: start.distance(hit.point),
    })
}

/// Where a tube's seam goes so that no rail crosses it: `None` where no rail's run meets
/// `u = 0`, or only runs that stand on it, else a `u` inside the widest stretch of the loop no run
/// covers, the breakpoint of `knots` of full multiplicity (a corner of every section)
/// nearest that stretch's middle if one lies in it, else the middle.
///
/// A rail's run between two sections is the shorter way round from its `u` at one to its
/// `u` at the next, where the stations put it (the pin's `interpolate_g`), with its ends.
///
/// # Errors
///
/// [`LoftRefusal::RailsRoundLoop`] where the runs cover the whole loop.
fn clear_seam(anchors: &[Vec<Anchor>], knots: &KnotVector) -> Result<Option<f64>, LoftError> {
    // The runs as stretches of `[0, 1]`, a run past either end cut in two.
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for per in anchors {
        for w in per.windows(2) {
            let [a, b] = w else { continue };
            let mut d = b.u - a.u;
            if d > 0.5 {
                d -= 1.0;
            } else if d < -0.5 {
                d += 1.0;
            }
            let (lo, hi) = (a.u.min(a.u + d), a.u.max(a.u + d));
            let k = lo.floor();
            let (lo, hi) = (lo - k, hi - k);
            if hi > 1.0 {
                runs.extend([(lo, 1.0), (0.0, hi - 1.0)]);
            } else {
                runs.push((lo, hi));
            }
        }
    }
    // A run that stands on the seam ([`on_seam`]) does not cross it: the rail is held along the
    // seam's edge, as a rail on any other corner is along its wall's (PF7610).
    let crosses = |&(lo, hi): &(f64, f64)| (lo <= 0.0 || hi >= 1.0) && (lo, hi) != (0.0, 0.0);
    if !runs.iter().any(crosses) {
        return Ok(None);
    }
    runs.sort_by(|a, b| a.0.total_cmp(&b.0));
    // The widest stretch between runs, round the loop: from the end of what is covered so far
    // to the start of the next run, and from the last end round to the first start.
    let mut widest: Option<(f64, f64)> = None;
    let mut reach = f64::NEG_INFINITY;
    let mut take = |from: f64, to: f64| {
        if to > from && widest.is_none_or(|(a, b)| to - from > b - a) {
            widest = Some((from, to));
        }
    };
    let first = runs.first().map_or(0.0, |r| r.0);
    for &(lo, hi) in &runs {
        if reach > f64::NEG_INFINITY {
            take(reach, lo);
        }
        reach = reach.max(hi);
    }
    take(reach, first + 1.0);
    let (a, b) = widest.ok_or(LoftError::Refused(LoftRefusal::RailsRoundLoop))?;
    let middle = 0.5 * (a + b);
    let corner = knots
        .breakpoints()
        .filter(|&(k, m)| m >= knots.degree() && 0.0 < k && k < 1.0)
        .map(|(k, _)| if k < a { k + 1.0 } else { k })
        .filter(|&k| a < k && k < b)
        .min_by(|x, y| (x - middle).abs().total_cmp(&(y - middle).abs()));
    let s = corner.unwrap_or(middle);
    Ok(Some(if s >= 1.0 { s - 1.0 } else { s }))
}

/// `curves`, closed (each one's ends within `gap`), each started at `s` instead of `u = 0`
/// and reparameterised onto `[0, 1]` by a shift: each is split at `s` and its piece above
/// put before its piece below, the old ends one point (their middle, [`NurbsCurve::joined`])
/// on a knot of multiplicity the degree at `1 - s`. Every curve is cut the same way, so they
/// stay compatible, and a skin through them at the same parameters is the skin through the
/// curves as they were, its seam moved.
fn seam_at(
    curves: &CompatibleCurves<3>,
    s: f64,
    gap: f64,
) -> Result<CompatibleCurves<3>, LoftError> {
    let (below, above) = curves.split(s)?;
    let mut turned = Vec::with_capacity(curves.count());
    for k in 0..curves.count() {
        let (Some(lo), Some(hi)) = (below.curve(k), above.curve(k)) else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let joined = hi.joined(&lo, gap)?;
        let p = joined.degree();
        let n = joined.knots().len();
        let knots: Vec<f64> = joined
            .knots()
            .iter()
            .enumerate()
            .map(|(i, &u)| {
                if i <= p {
                    0.0
                } else if i + p + 1 >= n {
                    1.0
                } else {
                    u - s
                }
            })
            .collect();
        turned.push(NurbsCurve::new(
            KnotVector::new(p, knots)?,
            joined.points().to_vec(),
            joined.weights().map(<[f64]>::to_vec),
        )?);
    }
    Ok(CompatibleCurves::from_curves(&turned)?)
}

/// A rail's point at its parameter `t`, and the section's nearest point to it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Hit {
    pub(super) t: f64,
    point: Point3,
    pub(super) foot: Foot,
}

/// The nearest point of `section` to `p`.
pub(super) fn nearest(
    section: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Foot, LoftError> {
    Ok(*section
        .invert_within(p, None, budget, stop)
        .map_err(inversion)?
        .foot())
}

/// A section's inversion failing: the budget, the stop, or our defect.
fn inversion(e: CurveError) -> LoftError {
    match e {
        CurveError::Exhausted(x) => LoftError::Exhausted(x),
        CurveError::Stopped => LoftError::Stopped(scx_num::budget::Stopped),
        other => LoftError::Defect(LoftDefect::Inversion(other)),
    }
}

/// Where `rail` passes nearest `section` (`curve`, on `[0, 1]`), searched as the
/// [module](self) says within `reach` of it.
pub(super) fn space_hit(
    rail: &NurbsCurve<3>,
    section: &Curve,
    curve: &NurbsCurve<3>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Hit, LoftError> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for q in curve.points() {
        for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(q) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    let mut chords = Vec::with_capacity(SECTION_CHORDS + 1);
    for j in 0..=SECTION_CHORDS {
        chords.push(point_at(curve, j as f64 / SECTION_CHORDS as f64)?);
    }
    let step = chords
        .windows(2)
        .filter_map(|w| match *w {
            [p, q] => Some(p.distance(q)),
            _ => None,
        })
        .fold(0.0, f64::max);
    let degree = rail.degree();
    let d = rail.domain();
    let (r0, r1) = (d.min(), d.max());
    let mut pieces: Vec<(f64, f64)> = Vec::new();
    for w in rail.knots().windows(2) {
        let [k0, k1] = *w else { continue };
        let (a, b) = (k0.max(r0), k1.min(r1));
        if b <= a {
            continue;
        }
        if degree <= 1 {
            pieces.push((a, b));
        } else {
            for j in 0..RAIL_PIECES {
                let f0 = j as f64 / RAIL_PIECES as f64;
                let f1 = (j + 1) as f64 / RAIL_PIECES as f64;
                pieces.push((a + (b - a) * f0, a + (b - a) * f1));
            }
        }
    }
    // Per piece near the section: its range and the seed; the nearest piece seeds alone if
    // none is near.
    let mut near: Vec<(f64, f64, f64)> = Vec::new();
    let mut nearest_piece: Option<((f64, f64, f64), f64)> = None;
    for (a, b) in pieces {
        let (pa, pb) = (point_at(rail, a)?, point_at(rail, b)?);
        let sag = if degree <= 1 {
            0.0
        } else {
            2.0 * point_at(rail, 0.5 * (a + b))?.distance(pa + (pb - pa) * 0.5)
        };
        let pad = reach + step + sag;
        let overlaps = pa
            .to_array()
            .into_iter()
            .zip(pb.to_array())
            .zip(lo.into_iter().zip(hi))
            .all(|((x, y), (l, h))| x.max(y) >= l - pad && x.min(y) <= h + pad);
        if !overlaps {
            continue;
        }
        let mut seed: Option<(f64, f64)> = None;
        for w in chords.windows(2) {
            let [q0, q1] = *w else { continue };
            let SegmentsNearest {
                along: s,
                distance: dist,
            } = segment_nearest(pa, pb, q0, q1);
            if seed.is_none_or(|(_, best)| dist < best) {
                seed = Some((s, dist));
            }
        }
        let Some((s, dist)) = seed else { continue };
        let cand = (a, b, a + (b - a) * s);
        if nearest_piece.is_none_or(|(_, best)| dist < best) {
            nearest_piece = Some((cand, dist));
        }
        if dist <= pad {
            near.push(cand);
        }
    }
    if near.is_empty() {
        near.push(nearest_piece.map_or((r0, r1, 0.5 * (r0 + r1)), |(c, _)| c));
    }
    let mut best: Option<Hit> = None;
    for (a, b, t0) in near {
        let mut at = |t: f64| -> Result<Hit, LoftError> {
            let point = point_at(rail, t)?;
            Ok(Hit {
                t,
                point,
                foot: nearest(section, point, budget, stop)?,
            })
        };
        let (mut lo, mut hi) = (a, b);
        let mut x = hi - GOLDEN * (hi - lo);
        let mut y = lo + GOLDEN * (hi - lo);
        let (mut dx, mut dy) = (at(x)?.foot.distance, at(y)?.foot.distance);
        for _ in 1..GOLDEN_STEPS {
            if dx < dy {
                hi = y;
                (y, dy) = (x, dx);
                x = hi - GOLDEN * (hi - lo);
                dx = at(x)?.foot.distance;
            } else {
                lo = x;
                (x, dx) = (y, dy);
                y = lo + GOLDEN * (hi - lo);
                dy = at(y)?.foot.distance;
            }
        }
        let mut here = at(0.5 * (lo + hi))?;
        for t in [a, b, t0] {
            let h = at(t)?;
            if h.foot.distance < here.foot.distance {
                here = h;
            }
        }
        if best.is_none_or(|b| here.foot.distance < b.foot.distance) {
            best = Some(here);
        }
    }
    best.ok_or(LoftError::Defect(LoftDefect::Matching))
}

/// Where two segments come nearest ([`segment_nearest`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SegmentsNearest {
    /// The share along the first segment, in `[0, 1]`, of its nearest point.
    pub along: f64,
    /// The distance between the two nearest points.
    pub distance: f64,
}

/// The parameters the skin through `curves` has them at: their chord lengths.
fn parameters(curves: &CompatibleCurves<3>) -> Result<Vec<f64>, LoftError> {
    let net = Net::new(
        curves.count(),
        curves.knot_vector().point_count(),
        curves.points().to_vec(),
    )?;
    Ok(grid_parameters(&net, Param::ChordLength)
        .map_err(|e| LoftError::Defect(LoftDefect::Fit(e)))?
        .0)
}

/// The nearest points of the segments `p0 p1` and `q0 q1`: the share along the first, and
/// their distance (Ericson, Real-Time Collision Detection §5.1.9). Where the segments are
/// parallel the share is the one from the first's start (any share on the overlap is
/// nearest); a segment of no length is its point.
///
/// Public for SolidCraft's guide-rail lofts (kernel `loft_rails`: `rail_points` and
/// `rail_curve_hit` find where a rail polyline meets a section's segments), which called the
/// pin's `sweep::railed::segment_segment_closest`; the space loft's rail stations use it here.
#[must_use]
pub fn segment_nearest(p0: Point3, p1: Point3, q0: Point3, q1: Point3) -> SegmentsNearest {
    let (d1, d2, r) = (p1 - p0, q1 - q0, p0 - q0);
    let (a, e, f) = (d1.dot(d1), d2.dot(d2), d2.dot(r));
    let (s, t) = if a <= f64::MIN_POSITIVE && e <= f64::MIN_POSITIVE {
        (0.0, 0.0)
    } else if a <= f64::MIN_POSITIVE {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = d1.dot(r);
        if e <= f64::MIN_POSITIVE {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = d1.dot(d2);
            let denom = a * e - b * b;
            let mut s = if denom > 0.0 {
                ((b * f - c * e) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t = (b * s + f) / e;
            if t < 0.0 {
                t = 0.0;
                s = (-c / a).clamp(0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = ((b - c) / a).clamp(0.0, 1.0);
            }
            (s, t)
        }
    };
    SegmentsNearest {
        along: s,
        distance: (p0 + d1 * s).distance(q0 + d2 * t),
    }
}

/// The middle of each of the section `curves`, by length; of one that is a point, that point.
// perf: each curve's control points, and eight points of it a knot span, charged as they are read.
fn middles(
    curves: &[NurbsCurve<3>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, LoftError> {
    let mut out = Vec::with_capacity(curves.len());
    for (k, c) in curves.iter().enumerate() {
        let points = c.points();
        let point = paid(points.len(), budget, stop, || {
            let first = points.first()?;
            points.iter().all(|p| p == first).then_some(*first)
        })?;
        out.push(match point {
            Some(p) => Point3::from_array(p),
            None => centroid_by(c, k, || pay(GAUSS_8.len(), budget, stop))?,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// One rail's anchors at `us`.
    fn rail(us: &[f64]) -> Vec<Anchor> {
        us.iter()
            .map(|&u| Anchor {
                t: 0.0,
                u,
                on: Point3::new(0.0, 0.0, 0.0),
                nudge: Vec3::ZERO,
            })
            .collect()
    }

    /// The degree-1 knots of a square loop: corners at the quarters.
    fn square() -> KnotVector {
        KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap()
    }

    /// The middles of sections are work: a square of 4000 chords and a point are charged by control point
    /// and by span read, a grant one short says so, and a stop between two spans ends the walk there.
    #[test]
    fn the_middles_of_sections_are_charged_and_polled() {
        let n = 1000_i32;
        let side = |i: i32| 2.0 * f64::from(i) / f64::from(n) - 1.0;
        let mut points = Vec::new();
        for turn in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
            points.extend((0..n).map(|i| {
                let [c, s] = turn;
                [3.0 + c * side(i) + s, 5.0 + s * side(i) - c, 7.0]
            }));
        }
        points.extend(points.first().copied());
        let chords = points.len() - 1;
        let mut knots = vec![0.0];
        knots.extend((0..=chords).map(|i| i as f64));
        knots.push(chords as f64);
        let knots = KnotVector::new(1, knots).expect("knots");
        let dense = NurbsCurve::new(knots, points, None).expect("a section");
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).expect("knots");
        let point = NurbsCurve::new(knots, vec![[1.0, 2.0, 9.0]; 2], None).expect("a point");
        let curves = [dense, point];
        let mut budget = Budget::new(1 << 20);
        let got = middles(&curves, &mut budget, &Stop::new()).expect("read");
        assert!(
            got[0].distance(Point3::new(3.0, 5.0, 7.0)) < 1e-9,
            "{got:?}"
        );
        assert_eq!(got[1], Point3::new(1.0, 2.0, 9.0));
        assert_eq!(budget.used(), 4001 + 8 * 4000 + 2);
        for grant in [4000, 4001 + 8 * 2000, budget.used() - 1] {
            let short = middles(&curves, &mut Budget::new(grant), &Stop::new());
            assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
        }
        let (stop, budget) = (Stop::new(), &mut Budget::new(1 << 20));
        let mut spans = 0;
        let stopped = centroid_by(&curves[0], 0, || {
            spans += 1;
            if spans == 5 {
                stop.set();
            }
            pay(8, budget, &stop)
        });
        assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
        assert_eq!(spans, 5);
    }

    /// A foot within roundings of `u = 0` or `1` is the seam's only where it is that point: on a
    /// square whose first side is four roundings of the parameter long, a foot half along it
    /// stays, and one at either end is the corner, its distance from the rail's point kept.
    #[test]
    fn a_foot_goes_to_the_seam_only_where_it_is_that_point() {
        let side = 4.0 * f64::EPSILON;
        let k = vec![0.0, 0.0, side, 0.5, 0.75, 1.0, 1.0];
        let pts = [
            [0.0; 3],
            [20.0, 0.0, 0.0],
            [20.0, 20.0, 0.0],
            [0.0, 20.0, 0.0],
            [0.0; 3],
        ];
        let c = NurbsCurve::new(KnotVector::new(1, k).unwrap(), pts.to_vec(), None).unwrap();
        for (at, seam) in [(0.0, true), (0.5 * side, false), (1.0, true)] {
            let point = point_at(&c, at).unwrap();
            let rail = Point3::new(point.x, point.y - 0.5, 0.0);
            let foot = Foot {
                at,
                point,
                distance: 0.5,
            };
            let hit = Hit {
                t: 0.0,
                point: rail,
                foot,
            };
            let got = on_seam(&c, &hit, 1e-6).unwrap();
            assert_eq!(got.at, if seam { 0.0 } else { at });
            assert_eq!((got.point, got.distance), (point, 0.5), "at {at}");
        }
    }

    #[test]
    fn a_seam_no_rail_crosses_stays() {
        assert_eq!(clear_seam(&[rail(&[0.3, 0.4])], &square()).unwrap(), None);
        // A rail that stands on it crosses it nowhere.
        let on = [rail(&[0.0, 0.0]), rail(&[0.5, 0.5])];
        assert_eq!(clear_seam(&on, &square()).unwrap(), None);
    }

    #[test]
    fn a_rail_across_the_seam_moves_it_to_the_corner_in_the_widest_gap() {
        // 0.95 to 0.05 the short way round crosses u = 0; the gap (0.05, 0.95) holds the
        // corners 0.25, 0.5 and 0.75, and 0.5 is its middle.
        assert_eq!(
            clear_seam(&[rail(&[0.95, 0.05])], &square()).unwrap(),
            Some(0.5)
        );
        // A rail on the seam itself, its end read as u = 1, crosses it nowhere.
        assert_eq!(clear_seam(&[rail(&[1.0, 0.0])], &square()).unwrap(), None);
        // With no corner in the widest gap, its middle: of the gaps (0.1, 0.2) and (0.5, 0.9)
        // of a single cubic span, 0.7.
        let smooth =
            KnotVector::new(3, vec![0.0; 4].into_iter().chain([1.0; 4]).collect()).unwrap();
        let s = clear_seam(&[rail(&[0.9, 0.1]), rail(&[0.2, 0.5])], &smooth).unwrap();
        assert!((s.unwrap() - 0.7).abs() < 1e-15, "{s:?}");
    }

    #[test]
    fn rails_round_the_whole_loop_are_refused() {
        let runs = [rail(&[0.0, 0.4]), rail(&[0.4, 0.8]), rail(&[0.8, 0.0])];
        assert_eq!(
            clear_seam(&runs, &square()),
            Err(LoftError::Refused(LoftRefusal::RailsRoundLoop))
        );
    }

    /// A degree-1 curve through `pts` on `[0, 1]`, evenly spaced knots.
    fn line_through(pts: &[[f64; 3]]) -> NurbsCurve<3> {
        let n = pts.len() - 1;
        let mut k = vec![0.0];
        k.extend((0..=n).map(|i| i as f64 / n as f64));
        k.push(1.0);
        NurbsCurve::new(KnotVector::new(1, k).unwrap(), pts.to_vec(), None).unwrap()
    }

    fn planes_of(sections: &[CurveSection]) -> Vec<Option<(Point3, Vec3)>> {
        planes_along(sections, &[])
    }

    fn planes_along(
        sections: &[CurveSection],
        rails: &[NurbsCurve<3>],
    ) -> Vec<Option<(Point3, Vec3)>> {
        let rails: Vec<Rail> = rails
            .iter()
            .map(|r| Rail::Nurbs(Arc::new(r.clone())))
            .collect();
        let curves: Vec<NurbsCurve<3>> = sections.iter().map(|s| s.curve.clone()).collect();
        let on: Vec<Curve> = curves
            .iter()
            .map(|c| Curve::Nurbs(Arc::new(c.clone())))
            .collect();
        let mut budget = Budget::unlimited();
        met_planes(
            sections,
            &curves,
            &on,
            &rails,
            1e-3,
            1e-5,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
        .0
    }

    /// SolidCraft's `section_planes` (#4056): a straight section drawn on XZ takes the plane
    /// through its line that the nearest curved section faces (x), through its chord; the
    /// curved section keeps its plane; with every section straight, the straight ones face
    /// along the loft; a section in space stays in space.
    #[test]
    fn a_straight_section_takes_the_plane_the_loft_meets_it_in() {
        let curved = CurveSection {
            curve: line_through(&[[100.0, 0.0, 0.0], [100.0, 30.0, 5.0], [100.0, 40.0, 20.0]]),
            plane: Some((Point3::new(100.0, 0.0, 0.0), UnitVec3::X)),
        };
        let straight = |x: f64| CurveSection {
            curve: line_through(&[[x, 0.0, 0.0], [x, 0.0, 20.0]]),
            plane: Some((Point3::new(x, 0.0, 0.0), UnitVec3::Y)),
        };
        let met = planes_of(&[straight(0.0), curved.clone()]);
        let (o, n) = met[0].unwrap();
        assert!(o.distance(Point3::ORIGIN) < 1e-12, "{o:?}");
        assert!((n - Vec3::X).length() < 1e-12, "{n:?}");
        assert_eq!(met[1], Some((curved.plane.unwrap().0, Vec3::X)));
        // Both straight, the second along y: each faces along the loft, square to its line.
        let mut far = straight(0.0);
        far.curve = line_through(&[[3.0, 50.0, 0.0], [3.0, 50.0, 20.0]]);
        let met = planes_of(&[straight(0.0), far.clone()]);
        let along = Vec3::new(3.0, 50.0, 0.0).normalized().unwrap().as_vec();
        for (k, m) in met.iter().enumerate() {
            let n = m.unwrap().1;
            assert!((n - along).length() < 1e-12, "{k}: {n:?}");
        }
        // A section in space stays in space.
        let mut space = straight(0.0);
        space.plane = None;
        assert_eq!(planes_of(&[space, curved])[0], None);
    }

    /// Upright lines 10 high through `at`, drawn in the plane x.
    fn uprights<const N: usize>(at: [[f64; 3]; N]) -> [CurveSection; N] {
        at.map(|[x, y, z]| CurveSection {
            curve: line_through(&[[x, y, z], [x, y, z + 10.0]]),
            plane: Some((Point3::new(x, y, z), UnitVec3::X)),
        })
    }

    fn normals_along(sections: &[CurveSection], rails: &[NurbsCurve<3>]) -> Vec<Vec3> {
        let met = planes_along(sections, rails).into_iter();
        met.map(|m| m.unwrap().1.normalized().unwrap().as_vec())
            .collect()
    }

    #[track_caller]
    fn faces(got: &[Vec3], right: &[[f64; 3]]) {
        assert_eq!(got.len(), right.len());
        for (k, (n, r)) in got.iter().zip(right).enumerate() {
            let r = Vec3::from_array(*r).normalized().unwrap().as_vec();
            assert!((*n - r).length() < 1e-7, "{k}: {n:?} for {r:?}");
        }
    }

    /// The quarter of a circle of 30 from the origin, up the y axis and over to the left, at the height `z`.
    fn quarter(z: f64) -> NurbsCurve<3> {
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0, z], [0.0, 30.0, z], [-30.0, 30.0, z]],
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap()
    }

    /// tangency-labs/scx#3217: with one rail a straight section faces along it where it meets it, at an end
    /// and on the way, whichever way the rail runs and whatever faces the other sections have. With two
    /// rails, or a rail that does not reach it, it faces along the loft as before.
    #[test]
    fn a_straight_section_faces_along_the_one_rail_where_it_meets_it() {
        let r = 30.0 * core::f64::consts::FRAC_1_SQRT_2;
        let three = uprights([[0.0; 3], [r - 30.0, r, 0.0], [-30.0, 30.0, 0.0]]);
        let along = [[0.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0]];
        for z in [0.0, 5.0, 10.0] {
            faces(&normals_along(&three, &[quarter(z)]), &along);
        }
        let back = normals_along(&three, &[quarter(10.0).reversed()]);
        faces(&back, &along);
        // One of them curved: it keeps its own plane, and the others do not take it.
        let mut bowed = three.clone();
        bowed[2].curve =
            line_through(&[[-30.0, 30.0, 0.0], [-30.0, 32.0, 5.0], [-30.0, 30.0, 10.0]]);
        faces(
            &normals_along(&bowed, &[quarter(10.0)]),
            &[along[0], along[1], [1.0, 0.0, 0.0]],
        );
        let chords = [[r - 30.0, r, 0.0], [-r, 30.0 - r, 0.0], [-r, 30.0 - r, 0.0]];
        faces(
            &normals_along(&three, &[quarter(0.0), quarter(10.0)]),
            &chords,
        );
        faces(&normals_along(&three, &[quarter(10.5)]), &chords);
    }

    /// On a corner of the rail a section between two others halves it, and the first and the last face along
    /// the leg the loft goes on, though the rail runs on past them.
    #[test]
    fn a_straight_section_on_a_corner_of_the_rail_halves_it() {
        let rail = line_through(&[
            [40.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 30.0, 0.0],
            [-30.0, 30.0, 0.0],
            [-30.0, 90.0, 0.0],
        ]);
        let three = uprights([[0.0; 3], [0.0, 30.0, 0.0], [-30.0, 30.0, 0.0]]);
        let along = [[0.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [-1.0, 0.0, 0.0]];
        faces(&normals_along(&three, core::slice::from_ref(&rail)), &along);
        faces(&normals_along(&three, &[rail.reversed()]), &along);
    }

    /// A rail that runs almost along the section where it meets it does not say how it faces: the section
    /// faces along the loft as before. One that climbs less steeply does, square to the section's line.
    #[test]
    fn a_rail_almost_along_a_straight_section_does_not_turn_it() {
        let two = uprights([[0.0; 3], [40.0, 30.0, 0.0]]);
        let (chord, along_y) = ([40.0, 30.0, 0.0], [0.0, 1.0, 0.0]);
        // the sine of the angle it leaves the first section at, up its line and off it along y
        for (off, right) in [
            (0.0_f64, chord),
            (0.04, chord),
            (0.06, along_y),
            (0.5, along_y),
        ] {
            let up = (1.0 - off * off).sqrt();
            let rail = NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![
                    [0.0, 0.0, 5.0],
                    [0.0, 10.0 * off, 5.0 + 10.0 * up],
                    [40.0, 30.0, 5.0],
                ],
                None,
            )
            .unwrap();
            let first = normals_along(&two, &[rail])[0];
            faces(&[first], &[right]);
        }
    }

    /// PF3557 (loft-review-1 R2): a section straight only within the tolerance (a quadratic
    /// whose middle control point stands 0.8 of `tol` off its chord, bowing to -x) takes the
    /// plane through its chord, so both its ends lie in the plane exactly; the plane through
    /// its middle (the pin's) stands a third of the bow (in x) past them, and the rails that
    /// start at the ends would stop short of it.
    #[test]
    fn a_nearly_straight_section_takes_the_plane_through_its_chord() {
        let curved = CurveSection {
            curve: line_through(&[[100.0, 0.0, 0.0], [100.0, 30.0, 5.0], [100.0, 40.0, 20.0]]),
            plane: Some((Point3::new(100.0, 0.0, 0.0), UnitVec3::X)),
        };
        let bow = CurveSection {
            curve: NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [-0.8e-3, 0.0, 10.0], [0.0, 0.0, 20.0]],
                None,
            )
            .unwrap(),
            plane: Some((Point3::ORIGIN, UnitVec3::Y)),
        };
        for given in [[bow.clone(), curved.clone()], [curved.clone(), bow.clone()]] {
            let k = usize::from(given[0].plane != bow.plane);
            let (o, n) = planes_of(&given)[k].unwrap();
            assert!((n - Vec3::X).length() < 1e-12, "{n:?}");
            for end in [Point3::ORIGIN, Point3::new(0.0, 0.0, 20.0)] {
                let off = (end - o).dot(n);
                assert!(off == 0.0, "end {end:?} stands {off} off the plane");
            }
        }
    }
}
