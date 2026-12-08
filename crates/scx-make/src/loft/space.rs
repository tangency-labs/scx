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
//! it lies in or none. The sections are made compatible and skinned open, at their chord
//! lengths, of degree `min(3, sections - 1)`: the plain loft. A section's normal is its
//! plane's, or for a section in space the plain loft's direction of travel there (the
//! central difference of its rows' middles); each is turned to agree with the one before.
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
//! nodes straight across the skin's `u`. The skin is written as two walls sharing their seams;
//! with [`SpaceEnds::Capped`], plane caps on the first and last sections' planes close it.
//!
//! **Refused**, naming why: fewer than two sections or a rail count outside `1..=16`; open
//! and closed sections mixed, or a section not finite; rails covering the whole loop of a
//! tube; caps asked for open sections or an end section with no plane; two neighbouring sections
//! on top of each other; a rail that misses a section, or whose parameters at the sections
//! turn back; two rails meeting on a section; and the rail loft's refusals for its stations.

use scx_brep::op::Cx;
use std::sync::Arc;

use scx_curve::{Curve, CurveError, Foot};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::Param;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::{Edge, grid_parameters};
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{Net, ParamAxis};

use scx_brep::{Document, FaceId};
use scx_nurbs_surface::NurbsSurface;

use super::build::LoftCertificate;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::grid::{Cap, Cells, Flat, Grid, Points, cap_face, finish_solid};
use super::guide::{Rounds, Start, WireAt, check_tolerance, rounds};
use super::rails::{Anchor, MAX_RAILS, Parts, Railed, Reach, middle};
use super::two_rails::{sheet, unit};
use super::warp::{WARP_SPANS, point_at, points_of, refine};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::MakeError;
use crate::sweep::RailFit;
use crate::sweep::rail::{Rail, crossing_at};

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
    let made =
        held(sections, rails, fit, tolerance, ends, cx, &mut budget).and_then(|(done, shape)| {
            if let Shape::Closed(caps) = shape {
                tube(done, caps, doc)
            } else {
                let Made { body, faces } = sheet(done, doc)?;
                Ok(Made {
                    body,
                    faces: SpaceLoft {
                        skin: SpaceSkin::Sheet(faces.face),
                        certificate: faces.certificate,
                    },
                })
            }
        });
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
    /// Through closed sections (`PF28b`): the open tube's two walls round the sections,
    /// sharing their seams, with no caps.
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

/// The walls of `done`'s skin closed round its sections, cut at the middle of its `u`, with
/// the plane `caps` on its first and last rows if given (a solid, as the closed planar
/// loft's [`Plan::body`](super::build::Plan::body)); every span is proved within the
/// tolerance.
fn tube(done: Rounds, caps: Option<[Cap; 2]>, doc: Document) -> Result<Made<SpaceLoft>, MakeError> {
    let skin = &done.skinned.surface;
    let dom = skin.domain();
    let us = [dom.x_min(), 0.5 * (dom.x_min() + dom.x_max()), dom.x_max()];
    let mut asm = match caps {
        Some(_) => Assembly::new(&doc)?,
        None => Assembly::one_sheet(&doc)?,
    };
    let Cells { faces: walls, rows } = Grid {
        skin,
        us: &us,
        vs: &[dom.y_min(), dom.y_max()],
        round: true,
        across: false,
        shift: 0,
        points: Points {
            rows: [None, None],
            columns: [None, None],
            inner: Vec::new(),
        },
        flat: Flat::Skin,
    }
    .write(&mut asm)?;
    let ends = match caps {
        Some([first, last]) => Some([
            cap_face(&mut asm, first, false, &[&rows[0]])?,
            cap_face(&mut asm, last, true, &[&rows[1]])?,
        ]),
        None => None,
    };
    let body = finish_solid(asm)?;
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
                spans: done.spans,
                held: done.held,
            },
        },
    })
}

/// The held rounds of [`loft_rails_space`] under the caller's `budget`, and the [`Shape`]:
/// open or closed sections (the first one's ends within the resolution; every other alike),
/// and for [`SpaceEnds::Capped`] the caps.
#[allow(clippy::too_many_arguments)]
fn held(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    ends: SpaceEnds,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Rounds, Shape), MakeError> {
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
    let net = Net::new(
        compatible.count(),
        compatible.knot_vector().point_count(),
        compatible.points().to_vec(),
    )
    .map_err(LoftError::from)?;
    let v = grid_parameters(&net, Param::ChordLength)
        .map_err(|e| LoftError::Defect(LoftDefect::Fit(e)))?
        .0;
    let skin_of = |wires: &CompatibleCurves<3>, v: &[f64]| -> Result<Skinned<3>, LoftError> {
        let degree = wires.count().saturating_sub(1).min(3);
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        Ok(skin(wires, v, degree, &open)?)
    };
    let plain = skin_of(&compatible, &v)?.surface;
    let mut normals: Vec<Vec3> = Vec::with_capacity(sections.len());
    for (k, (s, &vk)) in sections.iter().zip(&v).enumerate() {
        let n = match s.plane {
            Some((_, n)) => n.as_vec(),
            None => {
                middle(
                    &plain,
                    &v,
                    &plain.iso(ParamAxis::V, vk).map_err(LoftError::from)?,
                    vk,
                    k,
                )?
                .1
            }
        };
        let prev = normals.last().copied().unwrap_or(n);
        normals.push(if n.dot(prev) < 0.0 { -n } else { n });
    }
    let any_space = sections.iter().any(|s| s.plane.is_none());
    let reach = Reach::new(res, tolerance);
    let crossed: Vec<Rail> = rails
        .iter()
        .map(|r| Rail::Nurbs(Arc::new(r.clone())))
        .collect();
    let on_curves: Vec<Curve> = curves
        .iter()
        .map(|c| Curve::Nurbs(Arc::new(c.clone())))
        .collect();
    let mut anchors = Vec::with_capacity(rails.len());
    let mut held = Vec::new();
    for (rail, (r, crossing)) in rails.iter().zip(&crossed).enumerate() {
        let mut per: Vec<Anchor> = Vec::with_capacity(sections.len());
        for (section, ((s, on), (c, n))) in sections
            .iter()
            .zip(&on_curves)
            .zip(curves.iter().zip(&normals))
            .enumerate()
        {
            // A planar section is met where the rail crosses its plane, one in space where
            // the rail passes nearest; either within the reach.
            let hit = if let Some((origin, _)) = s.plane {
                let unit = n
                    .normalized()
                    .ok_or_else(|| refused(LoftRefusal::StepInPlane))?;
                let (t, point) = crossing_at(crossing, origin, unit, res).map_err(|fault| {
                    refused(LoftRefusal::RailCrossing {
                        rail,
                        at: WireAt::Section(section),
                        fault,
                    })
                })?;
                let foot = nearest(on, point, budget, stop)?;
                Hit { t, point, foot }
            } else {
                space_hit(r, on, c, reach.within, budget, stop)?
            };
            held.extend(reach.meet(rail, section, hit.foot.distance)?);
            per.push(Anchor {
                t: hit.t,
                u: hit.foot.at,
                on: hit.foot.point,
                nudge: hit.foot.point - hit.point,
            });
        }
        let steps = || {
            per.windows(2).filter_map(|w| match *w {
                [a, b] => Some(b.t - a.t),
                _ => None,
            })
        };
        if any_space && !(steps().all(|d| d > 0.0) || steps().all(|d| d < 0.0)) {
            return Err(refused(LoftRefusal::RailTurnsBack { rail }).into());
        }
        anchors.push(per);
    }
    // A tube's seam is moved, the same way on every section, to where no rail's run between
    // two sections crosses it: the span bound reads a node's `u` straight across the skin.
    let mut plain = plain;
    if closed && let Some(s) = clear_seam(&anchors, compatible.knot_vector())? {
        compatible = seam_at(&compatible, s, res)?;
        plain = skin_of(&compatible, &v)?.surface;
        for a in anchors.iter_mut().flatten() {
            a.u = (a.u - s).rem_euclid(1.0);
        }
    }
    let guides = Railed::of(
        Parts {
            rails,
            crossed,
            plain,
            v: v.clone(),
            normals,
            anchors,
            fit,
            pieces: 1,
            closed,
            sections: sections.len(),
            res,
            held,
        },
        &compatible,
    )?;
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
    let done = rounds(start, 1.0, &guides, tolerance, &skin_of, budget, stop)?;
    let shape = match (closed, ends) {
        (false, _) => Shape::Open,
        (true, SpaceEnds::Open) => Shape::Closed(None),
        (true, SpaceEnds::Capped) => Shape::Closed(Some(caps(sections, &done.skinned.surface)?)),
    };
    Ok((done, shape))
}

/// The caps of a closed loft on the planes of its first and last `sections`, each normal
/// turned out of the solid: against the skin's direction of travel at the first row, along
/// it at the last (the plain loft's [`middle`] there, read off `skin`).
fn caps(sections: &[CurveSection], skin: &NurbsSurface<3>) -> Result<[Cap; 2], LoftError> {
    let dom = skin.domain();
    let vs = [dom.y_min(), dom.y_max()];
    let last = sections.len().saturating_sub(1);
    let cap = |k: usize, v: f64, at_end: bool| -> Result<Cap, LoftError> {
        let Some((origin, normal)) = sections.get(k).and_then(|s| s.plane) else {
            return Err(LoftError::Refused(LoftRefusal::NoCap { section: k }));
        };
        let row = skin.iso(ParamAxis::V, v)?;
        let (centre, travel) = middle(skin, &vs, &row, v, k.min(last.saturating_sub(1)))?;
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

/// Where a tube's seam goes so that no rail crosses it: `None` where `u = 0` is already
/// clear of every rail's run, else a `u` inside the widest stretch of the loop no run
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
    if !runs.iter().any(|&(lo, hi)| lo <= 0.0 || hi >= 1.0) {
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
struct Hit {
    t: f64,
    point: Point3,
    foot: Foot,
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
fn space_hit(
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

    #[test]
    fn a_seam_no_rail_crosses_stays() {
        assert_eq!(clear_seam(&[rail(&[0.3, 0.4])], &square()).unwrap(), None);
    }

    #[test]
    fn a_rail_across_the_seam_moves_it_to_the_corner_in_the_widest_gap() {
        // 0.95 to 0.05 the short way round crosses u = 0; the gap (0.05, 0.95) holds the
        // corners 0.25, 0.5 and 0.75, and 0.5 is its middle.
        assert_eq!(
            clear_seam(&[rail(&[0.95, 0.05])], &square()).unwrap(),
            Some(0.5)
        );
        // A rail on the seam itself (its end read as u = 1): the gap is (0, 1) less nothing.
        assert_eq!(
            clear_seam(&[rail(&[1.0, 0.0])], &square()).unwrap(),
            Some(0.5)
        );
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
}
