// Written for solidcorex. Apache-2.0.
//! A plain sweep whose profile reaches past the centre of an arc piece (SolidCraft's
//! `smlib_sweeps::swept_run` with `bends_reached` and `halves_across`; kernel-crate audit
//! KC-1).
//!
//! The walls turn the profile about an arc piece's axis and refuse a profile that crosses
//! it ([`Refusal::TightArc`]): turned whole, the part past the axis would sweep back
//! through the rest. Such a bend is swept apart instead: the profile, where the path brings
//! it to the bend, is cut along the axis, and each side is revolved about the axis on its
//! own ([`revolve`]: the side on the path's side and the side past the axis, which wraps
//! round the axis the other way). The stretches between such bends sweep as before
//! ([`super::ends::plain`]). Each stretch joins the sides of the bends after it (up to the
//! next stretch), the sides nearer the path first (the sides of one bend meet each other only
//! along its axis, the stretch and the next bend's sides face to face); the sides of bends
//! the path starts with join the first stretch the same way. Then the stretches join
//! neighbours first ([`super::cornered::unite`]). The order is SolidCraft's `swept_run`.
//!
//! Taken only where it is decided whole up front ([`takes`]): an open path of lines and
//! arcs, each such bend joined smoothly (no corner) to the pieces either side it has, which
//! may be such bends too (PF3254), or a closed one with no corner at all, through its start
//! too (PF3072), its section any with no hole, a whole turn included (PF3850); else the walls refuse the bend as before. A closed path with corners is cut
//! into its smooth runs by module `cornered`, which sweeps each run reaching a bend this way. A bend at an end of
//! the path has no stretch there: what is left of both sides' caps there is the sweep's cap
//! ([`SweepFaces::start`], [`SweepFaces::end`]). A lone bend (PF3238) is its two sides alone;
//! turned at most half way they meet only along the axis, so the result is two solids
//! touching there (the swept point set), each with its own caps, all named. A profile
//! segment the axis cuts names both its walls ([`Wall::Split`], the side nearer the path
//! first) where both are faces of the result, and every piece's where the cut leaves it in
//! more ([`Wall::Pieces`], the pin's `halves_across`, PF4794); a segment lying on the axis
//! sweeps nothing ([`Wall::OnAxis`]); one whose faces all lie inside the stretches is
//! [`Wall::Buried`] (the side past the axis usually is: it sweeps round inside both legs).
//!
//! A bend between two straight legs whose profile is one stretch past the axis at every height is
//! not swept by its far side at all: the legs cover it, mitred there (module `mitred`, PF5371).
//!
//! Exact for lines, arcs, circles, ellipse and hyperbola arcs (the planar Boolean's exact
//! atoms); a cubic or a Bezier is cut as chords and put back exact, the sweep's basis then
//! the Boolean's [`CHORDED`](scx_planar::CHORDED) (owing `ChordArrangement`). Each side's
//! walls are surfaces of revolution; a run of segments the sweep joins (PF2617) revolves as
//! one wall on each side of the cut, its parts there found by the cut's sources.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_num::cert::Basis;
use scx_num::certified::{UNDERFLOW_ROOT, gamma};
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{LoopId, Region, RegionBooleanError, RegionOp, Segment, Which};

use super::cornered::{Part, unite};
use super::ends::turned;
use super::mitred;
use super::ring::{Flat, Ring};
use super::walls::crossing::{self, Asks};
use super::walls::{SweepFaces, reach};
use super::within::{Within, part};
use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{Arcs, one_curve_kinds};
use crate::flat_side::{dot, flattened, level, lies_flat, onto_axis, sizes, square_to, touches};
use crate::frames::{G1_TANGENTS, Path, Piece, Rotation, Station, Stop, frames};
use crate::revolve::{AsDrawn, Notes, Turn, Wall, revolve_joined_noted};
use scx_num::budget::Stopped;
use scx_num::units::{Length, Resolution};

/// The band the pin cuts a profile along a bend's axis at: SolidCraft's
/// `smlib_sweeps::halves_across` runs its planar boolean at `1e-7`. Here only a point test the
/// zone leaves on a boundary is decided at it (PF4089, [`scx_planar::boolean_with_sources_points`]).
const PIN_CUT: f64 = 1e-7;

/// The station at fraction `f` of `path`.
pub(super) fn station(path: &Path, f: f64) -> Result<Station, MakeError> {
    frames(path, &[Stop::At(f)])
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
        .first()
        .copied()
        .ok_or(MakeError::Defect(Defect::Interval))
}

/// A reached bend: its piece, its axis seen from the profile there.
pub(super) struct Bend {
    pub(super) piece: usize,
    pub(super) radius: f64,
    pub(super) reach: f64,
    /// The direction in the profile's plane from the path toward the axis, and the band
    /// about the axis (each side) within which the profile is not taken past it.
    pub(super) toward: (f64, f64),
    near: super::walls::Band,
    /// The magnitudes the reach past the axis is made of (the arc's centre's and start's
    /// distances from the origin, the radius and the reach), whose rounding (`gamma_8` of
    /// them, as `walls::keeps_off_axis` reads a circle on the axis) a reach past the axis
    /// must pass to be past it.
    pub(super) scale: f64,
}

impl Bend {
    fn seen(&self) -> mitred::Seen {
        mitred::Seen {
            radius: self.radius,
            reach: self.reach,
            toward: self.toward,
            scale: self.scale,
        }
    }

    /// PF3400: whether a lone bend's ([`super::walls::Cap::Lone`]) profile reaches past its
    /// axis by less than the zone (its band, [`super::walls::band`]) but past the rounding,
    /// through a segment other than a line that crosses the axis (a circle's lens past it).
    /// The walls would take that segment's wall for the horn torus between (`walls::wall`),
    /// moving the whole wall by up to half the reach; swept by sides instead, the side past
    /// the axis is a fin thinner than the resolution, gone ([`Fin::Gone`]), and the side on the
    /// path's side keeps its exact walls: only the lens is removed, recorded and warned.
    ///
    /// Only an outer loop that is one whole circle ([`Segment::Circle`]) is taken there, its
    /// holes short of the axis by the zone: [`lens_cut`] cuts the lens off the near side
    /// exactly, along the axis between the two points `s` either side of the circle's nearest
    /// approach where the circle crosses it, `s^2 = e (2 rho - e)` for radius `rho`. Both
    /// held past their rounding: `s` over the zone (the cut's line along the axis longer than
    /// the resolution) and `s / rho` twice the rate at which a curve must leave the axis to
    /// cross it ([`crate::revolve::CROSSING_RATE`], else revolve reads it as touching). Any
    /// other profile keeps the walls' horn torus, its sliver recorded there.
    fn lens_under_zone(&self, profile: &Region, zone: f64) -> bool {
        let past = self.reach - self.radius;
        let under = past > gamma(8) * self.scale && past < zone;
        if !under {
            return false;
        }
        let (dx, dy) = self.toward;
        let [Segment::Circle { radius: rho, .. }] = profile.outer().segments() else {
            return false;
        };
        let s = (past * (2.0 * rho - past)).max(0.0).sqrt();
        let holes_short = profile
            .holes()
            .iter()
            .all(|h| reach(h.segments(), (dx, dy), zone) < self.radius - zone);
        s > zone && s > 2.0 * crate::revolve::CROSSING_RATE * rho && holes_short
    }

    /// Whether a segment of `profile` other than a line runs from one side of the axis to
    /// the other (by more than the band each way): a side's wall then is a spindle piece
    /// of a surface of revolution.
    fn cuts_a_curve(&self, profile: &Region, zone: f64) -> bool {
        let (dx, dy) = self.toward;
        core::iter::once(profile.outer())
            .chain(profile.holes())
            .flat_map(scx_planar::Loop::segments)
            .filter(|g| !matches!(g, Segment::Line { .. }))
            .any(|g| {
                let one = core::slice::from_ref(g);
                let most = reach(one, (dx, dy), zone);
                let least = -reach(one, (-dx, -dy), zone);
                least < self.radius - self.near.short && most > self.radius + self.near.past
            })
    }
}

/// For each piece of `path`, whether it is an arc whose axis the profile, carried there by
/// the sweep, reaches past by more than the walls' corner band (walls' `AxisReach` rule).
/// `closed` is whether `path` closes: its bends then have walls at both ends, never a cap
/// ([`super::walls::capped`]), so the band is the one the walls read (PF3850: read as open,
/// a closed path's last bend took an end's band, the zone, and swept by sides while the
/// walls turned the others in place).
fn reached(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    closed: bool,
) -> Result<Vec<Option<Bend>>, MakeError> {
    Ok(bends_reached(profile, plane, path, zone, closed)?.0)
}

/// The bends reached and, by piece, the length of the legs' mitre at each ([`bends_reached`]).
type Reached = (Vec<Option<Bend>>, Vec<Option<f64>>);

/// [`reached`], and how long the legs' mitre past each bend's axis is where the legs are mitred
/// there ([`mitred::mitres`]): decided from the profile and the path alone. Such a bend is not
/// reached: the walls hold it, with the stretch it is in.
///
/// None is for a section that leans to the path ([`leans`]): cut along the axis, its sides would be
/// revolved as if drawn in a plane through it ([`carried`]), which makes the upright section's
/// body. The walls sweep it as it lies, and refuse it where a bend carries it both ways across its
/// own plane, past the axis (`along::one_way`): there it passes back through what it swept.
fn bends_reached(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    closed: bool,
) -> Result<Reached, MakeError> {
    if leans(plane, path)? {
        let none = path.joints().map(|_| None);
        return Ok((none.collect(), path.joints().map(|_| None).collect()));
    }
    let capped = super::walls::capped(path, closed, zone, lever(profile));
    let axes = axes(profile, plane, path, zone, &capped)?;
    let seen: Vec<_> = axes.iter().map(|b| b.as_ref().map(Bend::seen)).collect();
    let mitres = mitred::mitres(profile, path, &seen, closed, zone);
    let bends = axes
        .into_iter()
        .zip(&mitres)
        .map(|(b, mitre)| {
            b.filter(|b| {
                let cap = capped.get(b.piece).is_some_and(|c| c.any());
                mitre.is_none()
                    && (super::walls::past_band(b.radius - b.reach, b.near.past, cap)
                        || (matches!(capped.get(b.piece), Some(super::walls::Cap::Lone { .. }))
                            && b.lens_under_zone(profile, zone)))
            })
        })
        .collect();
    Ok((bends, mitres))
}

/// Whether a section in `plane` leans to `path`, as the walls read it (`walls::Plan`'s `oblique`):
/// its plane is not square to the start's tangent within [`G1_TANGENTS`], either way round. Along a
/// path without a corner it then leans alike everywhere, and its plane holds no bend's axis.
///
/// # Errors
///
/// A [`Defect`] when the start's station does not place.
fn leans(plane: &Frame, path: &Path) -> Result<bool, MakeError> {
    let (n, t) = (plane.z().as_vec(), station(path, 0.0)?.tangent.as_vec());
    Ok((n - t).length().min((n + t).length()) > G1_TANGENTS)
}

/// [`Refusal::TightArc`] at the first arc piece of `path` whose axis the profile placed in
/// `plane`, carried there by the sweep, reaches to within the walls' corner band
/// ([`super::walls::band`]): neither short of the axis by more than the band nor past it
/// ([`reached`]). The walls turn a vertex or an edge standing there about the axis in place
/// (their horn bend); module `cornered`'s runs, cut and united across lines whose mitres meet
/// or round a path swept in its smooth runs, do not (an edge on the axis sweeps a degenerate
/// torus: sweep-review-5 FIX 1), so those routes refuse such a section up front, before
/// building. `None` where every arc's axis is clear of the band. `closed` is whether `path`
/// closes (its bends then have no caps, [`super::walls::capped`]).
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
pub(super) fn on_axis(
    profile: &Region,
    plane: &Frame,
    (path, closed): (&Path, bool),
    zone: f64,
) -> Result<Option<MakeError>, MakeError> {
    let capped = super::walls::capped(path, closed, zone, lever(profile));
    Ok(axes(profile, plane, path, zone, &capped)?
        .into_iter()
        .flatten()
        .find(|b| {
            let gap = b.radius - b.reach;
            let cap = capped.get(b.piece).is_some_and(|c| c.any());
            // never under the zone: near a half turn the walls' band narrows under it (PF4275,
            // PF4273), where an open run sweeps by sides or on its true arc, but these routes'
            // cut runs still turn nothing in place within the zone of the axis
            let (short, past) = (b.near.short.max(zone), b.near.past.max(zone));
            gap <= short && !super::walls::past_band(gap, past, cap)
        })
        .map(|b| {
            MakeError::Refused(Refusal::TightArc {
                piece: b.piece,
                radius: b.radius,
                reach: b.reach,
            })
        }))
}

/// For each piece of `path`, its axis seen from the profile carried there by the sweep where
/// it is an arc (its reach toward the axis and the walls' corner band, [`super::walls::band`]
/// with its `capped` flag, [`super::walls::capped`]), else `None`.
fn axes(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    capped: &[super::walls::Cap],
) -> Result<Vec<Option<Bend>>, MakeError> {
    let outer = profile.outer().segments();
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let mut out = Vec::new();
    for (i, (piece, f, _)) in path.joints().enumerate() {
        let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *piece
        else {
            out.push(None);
            continue;
        };
        let st = station(path, f)?;
        let (ex, ey) = (st.turn.apply(x), st.turn.apply(y));
        let a = axis.as_vec();
        let d = start - centre;
        let radial = d - a * a.dot(d);
        let radius = radial.length();
        let Some(u) = radial.normalized() else {
            out.push(None);
            continue;
        };
        let u = u.as_vec() * -1.0;
        let inward = reach(outer, (u.dot(ex), u.dot(ey)), zone);
        out.push(Some(Bend {
            piece: i,
            scale: (centre - Point3::ORIGIN).length()
                + (start - Point3::ORIGIN).length()
                + radius
                + inward.abs(),
            radius,
            reach: inward,
            toward: (u.dot(ex), u.dot(ey)),
            near: super::walls::band(
                radius,
                zone,
                capped.get(i).copied().unwrap_or(super::walls::Cap::None),
                angle,
            ),
        }));
    }
    Ok(out)
}

/// Whether the plain sweep of `profile` along `path` takes this route (module docs).
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
pub(super) fn takes(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    closed: bool,
) -> Result<bool, MakeError> {
    let pieces: Vec<(Piece, bool)> = path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
    if pieces.iter().any(|(p, _)| matches!(p, Piece::Helix { .. })) || leans(plane, path)? {
        return Ok(false);
    }
    // no corner at either end of a bend: a bend at an end of an open path has no stretch on
    // that side, its sides' caps are the sweep's (PF3238, a lone bend both); two bends in a row
    // meet side to side (PF3254). Round a closed path (PF3072) only one with no corner at all,
    // its closing joint smooth too (the walls' G1 rule): its stretches then meet face to face
    // across every joint. A closed path with a corner is cut into its smooth runs first, each
    // run swept this way where it reaches a bend (module `cornered`, SolidCraft's
    // `sweep_from_start`: more than one smooth run goes to its `cornered`). Round a closed
    // path with no corner the sides and stretches are the swept point set whatever the
    // section (each side turned sweeps what the whole section turned sweeps there), so any
    // section with no hole is taken (PF3850; sweep-review-4 FIX 1-2's asymmetric sections
    // came out off the swept set only round paths with corners; `cornered` takes those only
    // where every run is mitred, PF4361). A bend split by the start (a bend at each side of it) is two bends whose
    // sides meet face to face across the start, as SolidCraft's `swept_run` joins its lead
    // sides to the last group; a whole turn (one piece) is its two sides each turned whole
    if closed
        && (path.corners().next().is_some() || !closing_smooth(path) || !profile.holes().is_empty())
    {
        return Ok(false);
    }
    let (bends, mitres) = bends_reached(profile, plane, path, zone, closed)?;
    refuse_slants_in_place(profile, plane, path, (&bends, &mitres), closed, zone)?;
    if bends.iter().all(Option::is_none) {
        return Ok(false);
    }
    let n = pieces.len();
    let smooth = |k: usize| {
        if closed && (k == 0 || k == n) {
            true
        } else {
            pieces.get(k).is_some_and(|(_, c)| !c)
        }
    };
    Ok(bends.iter().enumerate().all(|(i, b)| {
        b.is_none()
            || ((i == 0 && !closed || smooth(i)) && (i + 1 == n && !closed || smooth(i + 1)))
    }))
}

/// Whether `path`, swept with `profile` placed in `plane`, has a bend the profile reaches past
/// the axis of by more than the walls' corner band: round a closed path with corners, module
/// `cornered` sweeps such a path run by run, each run reaching a bend this way (PF3072),
/// with straight leads past its cut corners, so a bend next to a corner is smooth to its
/// lead (PF3357). Each such run is cut by the mitre where its cut is defined (PF4369), else
/// by its leads' parts past the mitres alone (`cornered`'s lead cutters): a box there bites
/// into the bend's sides, and the union loses what it takes (SolidCraft's `cornered` too: a
/// semicircle of radius 2 closed by its diameter, a bar 3 each side, builds 32.684 against
/// the swept 30 + 12.5 pi).
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
pub(super) fn reaches_a_bend(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<bool, MakeError> {
    if path
        .joints()
        .any(|(p, _, _)| matches!(p, Piece::Helix { .. }))
    {
        return Ok(false);
    }
    // a closed path with corners is swept run by run (module `cornered`), each run open
    Ok(reached(profile, plane, path, zone, false)?
        .iter()
        .any(Option::is_some))
}

/// The section's directions in `plane` across and along the bend of planar `path` at its
/// start: across, `w`, the normal of the path's plane crossed with the start's tangent, so a
/// bend about that normal turns toward `w`; along, that normal. `None` for a path not in one plane (or of one straight line), a
/// helix, or a section of `segments` tilted off the start's normal plane.
fn across(segments: &[Segment], plane: &Frame, path: &Path, zone: f64) -> Option<Across> {
    let pieces: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
    let (t, start) = pieces
        .first()
        .and_then(|p| p.tangents().map(|(t, _)| (t.as_vec(), p.start())))?;
    // the path's plane: an arc's axis, else the turn between two lines
    let normal = pieces
        .iter()
        .find_map(|p| match p {
            Piece::Arc { axis, .. } => Some(axis.as_vec()),
            _ => None,
        })
        .or_else(|| {
            pieces.iter().find_map(|p| match *p {
                Piece::Line { from, to } => t.cross(to - from).normalized().map(UnitVec3::as_vec),
                _ => None,
            })
        })?;
    let off = |q: Point3| (q - start).dot(normal).abs() <= zone;
    let planar = pieces.iter().all(|p| match *p {
        Piece::Line { from, to } => off(from) && off(to),
        Piece::Arc {
            centre,
            axis,
            start,
            ..
        } => {
            off(centre)
                && off(start)
                && axis.as_vec().cross(normal).length() * (start - centre).length() <= zone
        }
        Piece::Helix { .. } => false,
    });
    if !planar {
        return None;
    }
    across_in(segments, plane, t, normal, zone)
}

/// [`across`] for a path in the plane of `normal`, leaving its start along `t`.
fn across_in(
    segments: &[Segment],
    plane: &Frame,
    t: Vec3,
    normal: Vec3,
    zone: f64,
) -> Option<Across> {
    let w = normal.cross(t).normalized().map(UnitVec3::as_vec)?;
    let size = segments
        .iter()
        .flat_map(|s| [s.start(), s.end()])
        .map(|p| p.distance(Point2::ORIGIN))
        .fold(0.0, f64::max);
    // the mirror's line lies in the section's plane
    if w.dot(plane.z().as_vec()).abs() * size > zone {
        return None;
    }
    Some(Across {
        normal,
        w: (w.dot(plane.x().as_vec()), w.dot(plane.y().as_vec())),
        along: (
            normal.dot(plane.x().as_vec()),
            normal.dot(plane.y().as_vec()),
        ),
    })
}

/// A section's directions at the start of a planar path ([`across`]).
struct Across {
    /// The normal of the path's plane.
    normal: Vec3,
    /// Across the path in the section, `normal` crossed with the start's tangent, as a unit
    /// pair of the section plane's `x` and `y`.
    w: (f64, f64),
    /// Along `normal` in the section, likewise.
    along: (f64, f64),
}

/// Whether `profile`, placed in `plane` at the start of planar closed `path` turning one way
/// about `turn` (every corner and bend about its side, `cornered`'s `turns_one_way`), sweeps
/// round it in smooth runs as the mitre-trimmed body although it is not mirrored about the
/// path (PF4274): no hole, a convex polygon, and on the bends' inner side reaching the path
/// at every height it has there. Each run reaching past a bend is cut at its corners by its
/// leads' parts alone (`cornered`), so it keeps the swept points' union there; at a corner
/// turning one way that union is the mitre's but where a slice of the section across the
/// path lies wholly on the inner side, whose band runs on past the other run's (a bar
/// `[0.75, 2.5]` inside the 40 x 20 rectangle with one corner rounded 2 built 2.625 over the
/// mitre's 186.915, the pin's), so such a section was refused here; it is taken now where
/// every run is cut by the mitre at its corners (`cornered`'s `Taken::IfMitred`, PF4361).
/// Heights within `zone`.
pub(super) fn reaches_in(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    turn: Vec3,
    zone: f64,
) -> bool {
    if !profile.holes().is_empty() {
        return false;
    }
    let segments = profile.outer().segments();
    let Some(a) = across(segments, plane, path, zone) else {
        return false;
    };
    let side = if turn.dot(a.normal) > 0.0 { 1.0 } else { -1.0 };
    // each corner: how far in (across toward the bends' centres) and how high (along)
    let mut at = Vec::with_capacity(segments.len());
    for s in segments {
        let Segment::Line { start, .. } = *s else {
            return false;
        };
        at.push((
            side * (start.x * a.w.0 + start.y * a.w.1),
            start.x * a.along.0 + start.y * a.along.1,
        ));
    }
    // each corner with the next and the one after, round the loop
    let next = at.iter().cycle().skip(1);
    let after = at.iter().cycle().skip(2);
    // convex: every turn of the loop one way (a straight run between)
    let (mut left, mut right) = (false, false);
    for ((p, q), r) in at.iter().zip(next.clone()).zip(after) {
        let c = (q.0 - p.0) * (r.1 - q.1) - (q.1 - p.1) * (r.0 - q.0);
        left |= c > 0.0;
        right |= c < 0.0;
    }
    if left == right {
        return false;
    }
    // the heights where the section meets the path's line (across 0), and those it has on
    // the inner side
    let (mut on, mut inner) = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    let take = |r: &mut (f64, f64), h: f64| *r = (r.0.min(h), r.1.max(h));
    for (p, q) in at.iter().zip(next) {
        if p.0 >= 0.0 {
            take(&mut inner, p.1);
        }
        if p.0 == 0.0 {
            take(&mut on, p.1);
        } else if (p.0 < 0.0) != (q.0 < 0.0) && q.0 != 0.0 {
            let h = p.1 + (q.1 - p.1) * (p.0 / (p.0 - q.0));
            take(&mut on, h);
            take(&mut inner, h);
        }
    }
    on.0 <= on.1 && inner.0 >= on.0 - zone && inner.1 <= on.1 + zone
}

/// Whether `profile`, placed in `plane` at the start of planar `path`, has no hole and an
/// outer loop mirrored about the path: the reflection of the section across the plane
/// through the path's start spanned by its tangent and the normal of the path's plane maps
/// the loop onto itself (each line or arc segment onto one of the loop's, within `zone`, an
/// arc by its centre, ends and middle; round a closed path of lines that only just lies in a plane,
/// within what the section is carried off it more),
/// so it reaches as far into each bend as out of it. Only such sections are swept across a
/// line whose mitres meet (PF3073), and round a closed path past a bend's axis (PF3072) only
/// they and those [`reaches_in`] takes: an asymmetric or holed one there came out off the
/// swept set (sweep-review-4 FIX 1-2; PF3469 has since ruled the mitre-trimmed body). `false` for a path not in one plane (or of
/// one straight line), a helix, a section tilted off the start's normal plane, or a loop
/// with any other kind of segment.
///
/// `ring` is what the path is to the profile ([`Ring::round`]).
pub(super) fn mirror_symmetric(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    ring: Ring,
    zone: f64,
) -> bool {
    if !profile.holes().is_empty() {
        return false;
    }
    let segments = profile.outer().segments();
    // round a closed path of lines the plane is the whole ring's, not its first corner's, and a
    // section mirrored about the one line is off it on another by what it is carried off the plane
    let (set, zone) = match ring {
        Ring::Flat(Flat { normal, off }) => {
            let start = path.joints().next().and_then(|(p, ..)| p.tangents());
            let n = normal.as_vec();
            let set = start.and_then(|(t, _)| across_in(segments, plane, t.as_vec(), n, zone));
            (set, zone + 2.0 * off)
        }
        Ring::Folded => (None, zone),
        Ring::No => (across(segments, plane, path, zone), zone),
    };
    let Some(Across { w: d, .. }) = set else {
        return false;
    };
    let flip = |p: Point2| {
        let k = 2.0 * (p.x * d.0 + p.y * d.1);
        Point2::new(p.x - k * d.0, p.y - k * d.1)
    };
    let near = |a: Point2, b: Point2| a.distance(b) <= zone;
    let ends = |a: Point2, b: Point2, s: &Segment| {
        (near(a, s.start()) && near(b, s.end())) || (near(a, s.end()) && near(b, s.start()))
    };
    segments.iter().all(|s| match *s {
        Segment::Line { start, end } => segments
            .iter()
            .any(|o| matches!(o, Segment::Line { .. }) && ends(flip(start), flip(end), o)),
        // an arc by its centre, its ends and its middle: a half circle centred on the mirror
        // line, its ends on it too, maps its centre and ends onto its own but its middle
        // across (a half disc with its flat side on the path is not mirrored, sweep-review-5)
        Segment::Arc {
            centre, start, end, ..
        } => segments.iter().any(|o| {
            matches!(o, Segment::Arc { centre: c, .. } if near(flip(centre), *c))
                && ends(flip(start), flip(end), o)
                && near(flip(s.point_at(0.5)), o.point_at(0.5))
        }),
        _ => false,
    })
}

/// Whether closed `path` goes on smoothly through its start: the tangents at its end and its
/// start within the walls' G1 rule ([`G1_TANGENTS`], no closing corner).
pub(super) fn closing_smooth(path: &Path) -> bool {
    let mut pieces = path.joints().map(|(p, _, _)| p);
    let first = pieces.next();
    // (a path of one piece closes on itself)
    first.is_some_and(|first| goes_on(pieces.last().unwrap_or(first), first))
}

/// Whether the path goes on smoothly from the end of `before` to the start of `after`.
pub(super) fn goes_on(before: &Piece, after: &Piece) -> bool {
    match (after.tangents(), before.tangents()) {
        (Some((t_start, _)), Some((_, t_end))) => {
            (t_end.as_vec() - t_start.as_vec()).length() <= G1_TANGENTS
        }
        _ => false,
    }
}

/// The axis arc piece `p` turns right-handed about (its axis signed by its angle); `None`
/// where it is not an arc.
fn turning_axis(p: &Piece) -> Option<Vec3> {
    match *p {
        Piece::Arc { axis, angle, .. } => Some(axis.as_vec() * angle.signum()),
        _ => None,
    }
}

/// The profile's farthest from the path: the lever of its runs' axes
/// ([`super::walls::drift`]).
fn lever(profile: &Region) -> f64 {
    super::walls::farthest(profile.outer().segments())
}

/// The bend's frame, its turn, and the profile's outer loop and holes in the frame's plane
/// ([`carried`]).
type Carried = (Frame, f64, Vec<Segment>, Vec<Vec<Segment>>);

/// The profile placed in `plane`, where `path` brings it to `bend`: the frame at the centre of
/// the bend, its y axis the bend's axis and its z the path's tangent there, the bend's turn
/// about y, and the profile's loops in the frame's plane, the path at `x = -radius` and the axis
/// at `x = 0`.
fn carried(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    bend: &Bend,
) -> Result<Carried, MakeError> {
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let Some(&(
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        },
        f,
    )) = joints.get(bend.piece)
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let (k, turn) = if angle < 0.0 {
        (axis.as_vec() * -1.0, -angle)
    } else {
        (axis.as_vec(), angle)
    };
    let tight = || {
        MakeError::Refused(Refusal::TightArc {
            piece: bend.piece,
            radius: bend.radius,
            reach: bend.reach,
        })
    };
    let st = station(path, f)?;
    let t = st.tangent.as_vec();
    // revolve about the frame's y axis, the bend's; z the path's tangent so the profile's
    // plane maps to the frame's by a turn, not a mirror
    let frame = Frame::new(centre, t, k.cross(t)).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let (rx, ry) = (frame.x().as_vec(), frame.y().as_vec());
    if (ry - k).length() > 1e-9 {
        return Err(MakeError::Defect(Defect::PlaneFrame));
    }
    let ex = st.turn.apply(plane.x().as_vec());
    let rot = (ex.dot(rx), ex.dot(ry));
    let shift = ((st.at - centre).dot(rx), (st.at - centre).dot(ry));
    // a line, an arc or a circle turned in closed form; any other curve (an ellipse arc, a
    // cubic, a conic, a Bezier: PF2617, the runs it joins) as the rigid map's image, its
    // controls moved and weights kept (`skin::mapped`), exactly
    let rigid = Affine::from_axes(
        Vec3::new(rot.0, rot.1, 0.0),
        Vec3::new(-rot.1, rot.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(shift.0, shift.1, 0.0),
    );
    let moved = |segs: &[Segment]| -> Result<Vec<Segment>, MakeError> {
        segs.iter()
            .map(|g| {
                let one = core::slice::from_ref(g);
                if g.is_general() {
                    super::skin::mapped(one, &rigid).ok()
                } else {
                    turned(one, rot, shift)
                }
                .and_then(|mut v| v.pop())
                .ok_or_else(tight)
            })
            .collect()
    };
    let holes = profile
        .holes()
        .iter()
        .map(|h| moved(h.segments()))
        .collect::<Result<Vec<_>, _>>()?;
    let outer = moved(profile.outer().segments())?;
    Ok((frame, turn, outer, holes))
}

/// `mapped`, `profile` carried to `bend` ([`carried`]), cut along the axis: its pieces nearer the
/// path (`near`) or past the axis, each segment naming the profile's.
fn pieces_at_axis(
    mapped: &Region,
    near: bool,
    bend: &Bend,
    profile: &Region,
    cx: &Cx<'_>,
) -> Result<Vec<scx_planar::RegionPiece>, MakeError> {
    let res = cx.doc.resolution();
    // the path lies at x = -radius: the near side is x < 0
    let size = core::iter::once(profile.outer())
        .chain(profile.holes())
        .flat_map(scx_planar::Loop::segments)
        .map(|g| {
            let (a, b) = (g.start(), g.point_at(0.5));
            a.x.abs().max(a.y.abs()).max(b.x.abs()).max(b.y.abs())
        })
        .fold(bend.radius, f64::max);
    let far = 4.0 * (size + bend.radius) + 1.0;
    let corners = if near {
        [(-far, -far), (0.0, -far), (0.0, far), (-far, far)]
    } else {
        [(0.0, -far), (far, -far), (far, far), (0.0, far)]
    };
    let half: Vec<Segment> = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let half = Region::new(half, Vec::new(), res)?;
    let mut budget = cx.budget();
    // PF4089: a piece of the cut the zone leaves on a boundary is decided at the pin's
    // band ([`PIN_CUT`])
    let fine =
        Resolution::new(Length::from_mm(PIN_CUT)).ok_or(MakeError::Defect(Defect::Interval))?;
    let pieces = scx_planar::boolean_with_sources_points(
        &[mapped],
        &[&half],
        RegionOp::Intersect,
        (res, fine),
        &mut budget,
        cx.stop,
    )
    .map_err(|e| match e {
        RegionBooleanError::Stopped => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::BendCut(e)),
    })?;
    // A piece the cut itself pinches would turn into walls that touch along a curve.
    let pinches: usize = pieces.iter().map(|p| p.region.pinches().len()).sum();
    if pinches > mapped.pinches().len() {
        return Err(MakeError::Unsupported(Unsupported::BendCut(
            RegionBooleanError::Pinched,
        )));
    }
    Ok(pieces)
}

/// The walls of a sweep of the piece `region` of `profile`, by the profile's loops and segments,
/// `None` where the piece has no part of one: each segment of the piece names the profile's it
/// lies on (its `sources`), as the pin's `halves_across` names each piece by the profile piece
/// nearest its midpoint, any number of pieces a segment (PF4794).
pub(super) fn named_walls(
    profile: &Region,
    sources: &scx_planar::Sources,
    made: &[Vec<Wall>],
) -> Result<Vec<Vec<Option<Wall>>>, MakeError> {
    let mut walls: Vec<Vec<Option<Wall>>> = core::iter::once(profile.outer())
        .chain(profile.holes())
        .map(|l| vec![None; l.segments().len()])
        .collect();
    let loops = core::iter::once(&sources.outer).chain(sources.holes.iter());
    for (l, segs) in loops.enumerate() {
        for (j, from) in segs.iter().enumerate() {
            let Some(w) = made.get(l).and_then(|w| w.get(j)) else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            for s in from.iter().filter(|s| s.operand == Which::A) {
                let at = match s.in_loop {
                    LoopId::Outer => 0,
                    LoopId::Hole(h) => h + 1,
                };
                let Some(slot) = walls.get_mut(at).and_then(|w| w.get_mut(s.segment)) else {
                    return Err(MakeError::Defect(Defect::Interval));
                };
                *slot = Some(match slot.take() {
                    None => w.clone(),
                    Some(had) => joined(&[had, w.clone()]),
                });
            }
        }
    }
    Ok(walls)
}

/// The profile as drawn, seen from a bend: what the straight walls of the cut's pieces leave out is
/// read of it (PF7446), the pieces' own numbers carrying the rounding of the turn into the bend's
/// frame and of the cut.
struct Drawn<'r> {
    profile: &'r Region,
    /// The section's axes where the path starts, where the turns before the bend are proved to keep
    /// its axis as it stood to them ([`level`]).
    axes: Option<[Vec3; 2]>,
    axis: Vec3,
    /// The section's origin at the bend, a point of the bend's axis, and the section's axes there.
    from: [Point3; 2],
    placed: [Vec3; 2],
    /// Square to the axis in the section's plane, past it.
    across: Vec3,
    /// Along the axis, the way the bend turns: the heights of the cut's pieces.
    up: Vec3,
    /// Whether `placed` is as given: no turn before the bend rounded it.
    given: bool,
    /// The sizes a place is made of besides its own, and how many turns rounded it.
    size: f64,
    turns: f64,
}

/// The most parts of a segment [`Drawn::passing`] looks at.
const MOST_LOOKS: usize = 1024;

/// How a drawn segment passes a point of a bend's axis ([`Drawn::passing`]).
struct Passing {
    /// Where all of it that comes by the point is one run across the axis, how far that run is from
    /// the point at most, by the less of two bounds: the point's distance along the axis to the
    /// crossing, and the run's distance off the axis at the point's own height.
    through: Option<f64>,
    /// How far off the axis the farthest place by the point stands where it turns back or runs
    /// along the axis, at most: 0 with none.
    turn: f64,
}

/// The part of `[a, b]` that Newton's method on enclosures, with halving, leaves for the one zero
/// there of `off`, a function that rises over all of it, or falls: `off(t)` encloses its value at
/// `t`, and `rate(a, b)` its derivative over `[a, b]`, which does not hold 0. It is below 0 at the one
/// end and above it at the other, proved. The zero stays in the part: an end moves in only to a place
/// that is proved on that end's own side of the zero.
fn bracketed(
    (mut a, mut b): (f64, f64),
    rising: bool,
    off: impl Fn(f64) -> Ivl,
    rate: impl Fn(f64, f64) -> Ivl,
) -> (f64, f64) {
    // whether a value is proved the one that `off` has before the zero, or after it
    let before = |v: Ivl| if rising { v.hi < 0.0 } else { v.lo > 0.0 };
    let after = |v: Ivl| if rising { v.lo > 0.0 } else { v.hi < 0.0 };
    loop {
        let m = a + 0.5 * (b - a);
        if m <= a || m >= b {
            return (a, b);
        }
        let at = off(m);
        let to = Ivl::from(m) - at / rate(a, b);
        let (lo, hi) = (a.max(to.lo), b.min(to.hi));
        (a, b) = if lo <= hi && hi - lo < 0.5 * (b - a) {
            (lo, hi)
        } else if after(at) {
            // the rate changes too much over it for a step to halve it
            (a, m)
        } else if before(at) {
            (m, b)
        } else {
            // its middle is not told from the zero: a quarter goes where its inner end is proved on
            // the side that the outer one is on, until neither does
            let quarter = 0.25 * (b - a);
            let (lo, hi) = (a + quarter, b - quarter);
            match (lo > a && before(off(lo)), hi < b && after(off(hi))) {
                (false, false) => return (a, b),
                (low, high) => (if low { lo } else { a }, if high { hi } else { b }),
            }
        };
    }
}

/// A drawn vertex or centre by a bend's axis.
struct NearAxis {
    /// Where it stands past the axis and along it, as the cut's pieces are given.
    at: Point2,
    /// How far off the axis it is at most, 0 only where it is proved on it.
    off: f64,
    rounding: f64,
}

/// The profile as drawn, as the revolve of a cut's piece asks of it (PF7684).
struct Seen<'d, 'r> {
    drawn: &'d Drawn<'r>,
    /// The drawn points a point of the cut's within the resolution of the axis can be.
    near: Vec<NearAxis>,
    zone: f64,
}

impl AsDrawn for Seen<'_, '_> {
    /// The cut keeps a drawn point within the resolution of where it was drawn (its vertices are
    /// clustered by that), so `q` is one of those that near it, and is as far off as the farthest
    /// of them; with none it is a point the cut made ([`Drawn::cut_off`]).
    fn off(&self, q: Point2) -> f64 {
        (self.near.iter())
            .filter(|p| {
                let reach = self.zone + p.rounding;
                (p.at.x - q.x).abs() <= reach && (p.at.y - q.y).abs() <= reach
            })
            .map(|p| p.off)
            .reduce(f64::max)
            .unwrap_or_else(|| self.drawn.cut_off(q, self.zone))
    }

    fn touches(&self, centre: Point2, radius: f64) -> bool {
        let d = self.drawn;
        // the drawn arcs this circle can be, which must all touch
        let mut found = false;
        for s in d.segments() {
            let (c, r) = match *s {
                Segment::Arc {
                    centre, start, end, ..
                } => (
                    centre,
                    0.5 * ((start - centre).length() + (end - centre).length()),
                ),
                Segment::Circle { centre, radius, .. } => (centre, radius),
                _ => continue,
            };
            let reach = self.zone + d.rounding(c);
            let at = Point2::new(d.past(c).0, d.along(c));
            if (r - radius).abs() <= reach
                && (at.x - centre.x).abs() <= reach
                && (at.y - centre.y).abs() <= reach
            {
                if !d.touches(s, c) {
                    return false;
                }
                found = true;
            }
        }
        found
    }
}

impl<'r> Drawn<'r> {
    fn of(
        profile: &'r Region,
        plane: &Frame,
        path: &Path,
        bend: &Bend,
        frame: &Frame,
    ) -> Result<Self, MakeError> {
        let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
        let Some(&(Piece::Arc { centre, axis, .. }, f)) = joints.get(bend.piece) else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let st = station(path, f)?;
        let axis = axis.as_vec();
        let axes = [plane.x().as_vec(), plane.y().as_vec()];
        let before = joints.iter().take(bend.piece).map(|(p, _)| p);
        Ok(Self {
            profile,
            axes: level(before, axis).then_some(axes),
            axis,
            from: [st.at, centre],
            placed: axes.map(|v| st.turn.apply(v)),
            across: frame.x().as_vec(),
            up: frame.y().as_vec(),
            given: st.turn == Rotation::IDENTITY,
            size: sizes(&[centre, st.at]) + bend.radius,
            turns: (bend.piece + 1) as f64,
        })
    }

    /// The profile's segments, every loop's.
    fn segments(&self) -> impl Iterator<Item = &'r Segment> {
        core::iter::once(self.profile.outer())
            .chain(self.profile.holes())
            .flat_map(scx_planar::Loop::segments)
    }

    /// The most the place of the drawn point `q` is out by.
    fn rounding(&self, q: Point2) -> f64 {
        gamma(8) * (self.size + fmath::hypot(q.x, q.y)) * 4.0 * self.turns
    }

    /// How far past the axis the drawn point `q` stands, exactly, where no turn before the bend
    /// rounded the section's axes.
    fn past_exact(&self, q: Point2) -> Option<Expansion> {
        self.given.then(|| self.exactly(q, self.across))
    }

    /// Where the drawn point `q` stands along `d`, `across` the axis or `up` it, by the section's
    /// axes as they are held: only their own rounding is left out.
    fn exactly(&self, q: Point2, d: Vec3) -> Expansion {
        let [x, y] = self.placed;
        let [at, centre] = self.from;
        dot(at - Point3::ORIGIN, d)
            .sub(&dot(centre - Point3::ORIGIN, d))
            .add(&Expansion::of(q.x).mul(&dot(x, d)))
            .add(&Expansion::of(q.y).mul(&dot(y, d)))
    }

    /// How far past the axis the drawn point `q` stands, and whether it is on it, proved.
    fn past(&self, q: Point2) -> (f64, bool) {
        let [x, y] = self.placed;
        let [at, centre] = self.from;
        let off = (at - centre + x * q.x + y * q.y).dot(self.across);
        let on = self.past_exact(q).is_some_and(|d| d.sign() == 0);
        (off, on)
    }

    /// Where the drawn point `q` stands along the axis.
    fn along(&self, q: Point2) -> f64 {
        let [x, y] = self.placed;
        let [at, centre] = self.from;
        (at - centre + x * q.x + y * q.y).dot(self.up)
    }

    /// Whether the arc or circle `s` about `centre` is drawn touching the axis, proved
    /// ([`touches`]). [`Drawn::past_exact`] is a distance in the section's own measure only where
    /// it changes by exactly 1 over a length of 1, `across` and the section's axes being rounded.
    fn touches(&self, s: &Segment, centre: Point2) -> bool {
        let [x, y] = self.placed.map(|v| dot(v, self.across));
        let unit = x.mul(&x).add(&y.mul(&y)).sub(&Expansion::of(1.0)).sign() == 0;
        unit && (self.past_exact(centre)).is_some_and(|off| touches(s, &off))
    }

    /// How far past the axis the points of the drawn segment `s` at the parameters `[a, b]` stand,
    /// how far along it, and how fast they go past it and along it by the parameter, enclosed but
    /// for the rounding of the place ([`Drawn::rounding`]).
    fn over(&self, s: &Segment, a: f64, b: f64) -> [Ivl; 4] {
        let [x, y] = self.placed;
        let [at, centre] = self.from;
        let read = |d: Vec3, p: [Ivl; 2]| p[0] * x.dot(d).into() + p[1] * y.dot(d).into();
        let place = |d: Vec3, p: Point2<Ivl>| read(d, [p.x, p.y]) + (at - centre).dot(d).into();
        let (p, v) = s.enclose_over(a, b);
        let past = read(self.across, [v.x, v.y]);
        // the two coordinates apart lose how they move together: met with the mean value's
        let m = a + 0.5 * (b - a);
        let mean = place(self.across, s.enclose_over(m, m).0) + past * (Ivl::new(a, b) - m.into());
        let own = place(self.across, p);
        let off = Ivl::new(own.lo.max(mean.lo), own.hi.min(mean.hi));
        [off, place(self.up, p), past, read(self.up, [v.x, v.y])]
    }

    /// How the drawn segment `s` passes the point `q` of the axis: all of it that comes within
    /// `reach` of `q`, along the axis and across it, found by halving its parameters and keeping
    /// each part its enclosure cannot rule out. `None` where that does not settle.
    // perf: some tens of enclosures for each segment by a point the cut made on the axis
    fn passing(&self, s: &Segment, q: Point2, reach: f64, rounding: f64) -> Option<Passing> {
        let mut runs: Vec<(f64, f64, bool)> = Vec::new();
        let mut turn = None;
        let mut parts = vec![(0.0, 1.0)];
        let mut looks = 0;
        while let Some((a, b)) = parts.pop() {
            looks += 1;
            if looks > MOST_LOOKS {
                return None;
            }
            let [off, up, past, _] = self.over(s, a, b);
            if !(off.is_finite() && up.is_finite() && past.is_finite()) {
                return None;
            }
            if (off - q.x.into()).mig() > reach || (up - q.y.into()).mig() > reach {
                continue;
            }
            let one_way = past.mig() > 0.0;
            if one_way && off.hi - off.lo <= reach && up.hi - up.lo <= reach {
                let rising = past.lo > 0.0;
                match runs.last_mut() {
                    Some((_, end, way)) if *end == a && *way == rising => *end = b,
                    _ => runs.push((a, b, rising)),
                }
            } else if !one_way && past.mag() * (b - a) <= rounding {
                turn = Some(off.mag().max(turn.unwrap_or(0.0)));
            } else {
                let m = a + 0.5 * (b - a);
                if m <= a || m >= b {
                    return None;
                }
                parts.extend([(m, b), (a, m)]);
            }
        }
        let through = match (runs.as_slice(), turn) {
            (&[(a, b, rising)], None) => {
                // from the crossing to `q`'s height the run goes past the axis by no more than its
                // height changes times the most it leans: how far off the axis it is at `q`, which
                // is what a rounding of the place across the axis changes, not the height
                let [_, _, past, climb] = self.over(s, a, b);
                let lean = if climb.mig() > 0.0 {
                    (past / climb).mag().min(1.0)
                } else {
                    1.0
                };
                (self.crossing(s, q, (a, b), rising, rounding))
                    .map(|apart| (Ivl::from(apart) * lean.into()).hi)
            }
            _ => None,
        };
        Some(Passing {
            through,
            turn: turn.unwrap_or(0.0),
        })
    }

    /// How far along the axis from the point `q` of it the drawn segment `s` crosses it, at most,
    /// between the parameters `a` and `b`, over which it runs one way past the axis. `None` unless
    /// it is proved on one side at `a` and on the other at `b`, by more than `rounding`.
    fn crossing(
        &self,
        s: &Segment,
        q: Point2,
        (a, b): (f64, f64),
        rising: bool,
        rounding: f64,
    ) -> Option<f64> {
        let off = |t: f64| self.over(s, t, t)[0];
        let (low, high) = if rising { (a, b) } else { (b, a) };
        if !(off(low).hi < -rounding && off(high).lo > rounding) {
            return None;
        }
        // a straight side's own, exactly: no parameter need be near enough to it
        if let Segment::Line { start, end } = *s {
            let [from, to] = [start, end].map(|p| {
                let up = self.exactly(p, self.up).sub(&Expansion::of(q.y));
                (self.exactly(p, self.across), up)
            });
            let apart = from.1.mul(&to.0).sub(&to.1.mul(&from.0));
            let run = to.0.sub(&from.0);
            return Some((apart.enclosure() / run.enclosure()).mag());
        }
        if let Some(apart) = self.turn_crossing(s, q, rising) {
            return Some(apart.mag());
        }
        let (a, b) = bracketed((a, b), rising, off, |a, b| self.over(s, a, b)[2]);
        // the crossing is somewhere in it, so all of its height counts
        Some((self.over(s, a, b)[1] - q.y.into()).mag())
    }

    /// How far along the axis from the point `q` of it the drawn arc, circle or ellipse arc `s`
    /// crosses it where it goes past it `rising`, or falling, by the parameter: `None` for another
    /// kind, and where its circle is not told from touching the axis.
    ///
    /// With the centre `c` and the semi-axes `k a` and `k b`, each read across the axis (`x`) and
    /// along it (`y`), it crosses where `c_x + k (a_x cos + b_x sin) = 0`. That gives the cosine and
    /// the sine, and the height
    /// `c_y + (-c_x (a_x a_y + b_x b_y) +- (a_x b_y - b_x a_y) root) / m`, `m = a_x^2 + b_x^2` and
    /// `root^2 = k^2 m - c_x^2`, where `x` changes by the angle at the rate `-+ root`. So no angle is
    /// rounded: all but the root and the quotient is exact.
    fn turn_crossing(&self, s: &Segment, q: Point2, rising: bool) -> Option<Ivl> {
        let square = |v: &Expansion| v.mul(v);
        let (centre, a, ratio, sense, reach) = match *s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                // the arc's circle by each of its ends
                let to = [start, end].map(|p| {
                    let x = Expansion::difference(p.x, centre.x);
                    let y = Expansion::difference(p.y, centre.y);
                    square(&x).add(&square(&y))
                });
                (centre, Point2::new(1.0, 0.0), 1.0, sense, to)
            }
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            } => {
                let to = square(&Expansion::of(radius));
                (centre, Point2::new(1.0, 0.0), 1.0, sense, [to.clone(), to])
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                sense,
                ..
            } => {
                let one = Expansion::of(1.0);
                let to = [one.clone(), one];
                (centre, Point2::new(major.x, major.y), ratio, sense, to)
            }
            _ => return None,
        };
        let b = Point2::new(-a.y, a.x);
        let ratio = Expansion::of(ratio);
        let [(cx, ax, bx), (cy, ay, by)] = [self.across, self.up].map(|d| {
            let from = self.exactly(Point2::ORIGIN, d);
            let along = |v: Point2| self.exactly(v, d).sub(&from);
            (self.exactly(centre, d), along(a), along(b).mul(&ratio))
        });
        let m = square(&ax).add(&square(&bx));
        let [one, other] = reach.map(|k| k.mul(&m).sub(&square(&cx)).enclosure());
        let past = one.hull(other);
        if !past.is_positive() || m.sign() <= 0 {
            return None;
        }
        let across = ax.mul(&by).sub(&bx.mul(&ay)).enclosure() * past.sqrt();
        let still = (cy.sub(&Expansion::of(q.y)).mul(&m))
            .sub(&cx.mul(&ax.mul(&ay).add(&bx.mul(&by))))
            .enclosure();
        let up = if rising == (sense == scx_planar::Sense::Forward) {
            still - across
        } else {
            still + across
        };
        Some(up / m.enclosure())
    }

    /// How far off the axis the profile is drawn at `q`, at most: a point of the cut's within the
    /// resolution `zone` of the axis that is no drawn end.
    ///
    /// The cut puts one where the profile crosses the axis, and there is nothing to move: 0, where
    /// each segment drawn there is proved to cross it once, passing by `q`, and to do nothing else
    /// within the resolution of `q` ([`Drawn::passing`]), or to touch it there ([`Drawn::touches`]).
    /// Two roundings are allowed there, each no more than that of a place: how far `q` stands off the
    /// axis, and how far the side stands from `q`. Such a 0 says how far `q` was moved across the axis.
    /// It does not say where along the axis the side crosses: one that leans little may cross much
    /// farther from `q` than that. A side not placed that well counts for as far from `q` as it may be.
    ///
    /// The cut puts one too where the profile comes only within the resolution of the axis, and then
    /// the profile was that far off: by its nearest point, or by its farthest turning place there. A
    /// crossing elsewhere, however near, says nothing of `q`.
    fn cut_off(&self, q: Point2, zone: f64) -> f64 {
        let [x, y] = self.placed;
        let [at, centre] = self.from;
        let place = centre - at + self.across * q.x + self.up * q.y;
        let p = Point2::new(place.dot(x), place.dot(y));
        let rounding = self.rounding(p);
        let here = q.x.abs() + rounding;
        self.segments()
            .filter_map(|s| {
                let near = s.point_at(s.closest_param(p)?);
                let apart = (near - p).length();
                if apart > zone + rounding {
                    return None;
                }
                let on = q.x.abs() <= rounding;
                let off = self.past(near).0.abs();
                // its nearest point to `q` on the axis: the place it touches at, to the rounding
                if let Segment::Arc { centre, .. } | Segment::Circle { centre, .. } = *s
                    && on
                    && off <= rounding
                    && self.touches(s, centre)
                {
                    return Some(0.0);
                }
                let moved = here.max(off.max(apart) + rounding);
                // all that is known of any is that it is no farther than the cut moves it
                let most = zone + rounding;
                Some(match self.passing(s, q, most, rounding) {
                    Some(Passing { through, turn }) => match through {
                        Some(apart) if on && apart <= rounding => 0.0,
                        Some(apart) => moved.max(apart.min(most)),
                        None => moved.max(turn + rounding),
                    },
                    None => moved.max(most),
                })
            })
            .reduce(f64::max)
            // no drawn end and no drawn side: farther than the cut moves anything
            .unwrap_or(here + 2.0 * zone)
    }

    /// The profile as the revolve of a cut's piece asks of it.
    fn seen(&self, zone: f64) -> Seen<'_, 'r> {
        let mut near = Vec::new();
        for s in self.segments() {
            let middle = match *s {
                Segment::Arc { centre, .. }
                | Segment::Circle { centre, .. }
                | Segment::Ellipse { centre, .. } => Some(centre),
                _ => None,
            };
            for q in core::iter::once(s.start()).chain(middle) {
                let rounding = self.rounding(q);
                let (off, on) = self.past(q);
                // one within the resolution of a point that is within it of the axis
                if off.abs() <= 2.0 * zone + rounding {
                    near.push(NearAxis {
                        at: Point2::new(off, self.along(q)),
                        off: if on { 0.0 } else { off.abs() + rounding },
                        rounding,
                    });
                }
            }
        }
        Seen {
            drawn: self,
            near,
            zone,
        }
    }

    /// The profile's segments the piece's segment lies on.
    fn sources(&self, from: &[scx_planar::SegmentSource]) -> Vec<Segment> {
        from.iter()
            .filter(|s| s.operand == Which::A)
            .filter_map(|s| {
                let lp = match s.in_loop {
                    LoopId::Outer => self.profile.outer(),
                    LoopId::Hole(h) => self.profile.holes().get(h)?,
                };
                lp.segments().get(s.segment).copied()
            })
            .collect()
    }

    /// What the walls of the straight segments of `piece`, one of the cut's, leave out or fill,
    /// turned through `angle`: laid on the plane at their middle height ([`flattened`]) unless the
    /// segment drawn is proved square to the axis, or with a drawn end within the resolution of the
    /// axis put on it ([`onto_axis`]), or an end the cut made as [`Drawn::cut_off`] reads it.
    fn left_out(
        &self,
        piece: &Region,
        src: &scx_planar::Sources,
        angle: f64,
        zone: f64,
    ) -> Vec<Removed> {
        let mut out = Vec::new();
        let loops = core::iter::once(piece.outer()).chain(piece.holes());
        for (lp, from) in loops.zip(core::iter::once(&src.outer).chain(&src.holes)) {
            for (s, from) in lp.segments().iter().zip(from) {
                let Segment::Line { start, end } = *s else {
                    continue;
                };
                let lines = self.sources(from);
                if lines.is_empty() {
                    continue; // the cut's own line, on the axis
                }
                let ends = lines.iter().map(|l| [l.start(), l.end()]);
                let square = self.axes.is_some_and(|axes| {
                    (lines.iter().zip(ends.clone())).all(|(l, e)| {
                        matches!(l, Segment::Line { .. }) && square_to(e, axes, self.axis)
                    })
                });
                if square {
                    continue;
                }
                let own = |q: Point2| Point3::new(q.x, q.y, 0.0);
                let widest = ends.clone().flatten().map(|q| sizes(&[own(q)]));
                let size = (self.size + widest.fold(0.0, f64::max)) * 4.0 * self.turns;
                let rounding = gamma(8) * size;
                if lies_flat(start.y, end.y, zone) {
                    let line = (Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0));
                    out.push(flattened([own(start), own(end)], line, angle, size));
                }
                // the drawn ends within the resolution of the axis on this piece's side of it: the
                // piece ends there, wherever the cut or the revolve then put it
                let side = if start.x + end.x < 0.0 { -1.0 } else { 1.0 };
                let near: Vec<(f64, bool)> = (ends.clone().flatten().map(|d| self.past(d)))
                    .filter(|&(off, _)| off * side >= -rounding && off.abs() <= zone + rounding)
                    .collect();
                let e = [start, end]
                    .into_iter()
                    .filter(|q| q.x.abs() <= zone)
                    .map(|q| {
                        let drawn = near.iter().filter(|&&(_, on)| !on);
                        let most = drawn.fold(0.0, |m: f64, (off, _)| m.max(off.abs() + rounding));
                        // with none, a point the cut made
                        if near.is_empty() {
                            self.cut_off(q, zone)
                        } else {
                            most
                        }
                    })
                    .fold(0.0, f64::max);
                let far = start.x.abs().max(end.x.abs()) + rounding;
                let high = (start.y - end.y).abs() + rounding;
                out.extend(onto_axis(e, far, high, angle));
            }
        }
        out
    }
}

/// The two sides of a bend revolved, through piece `through` (the bend's own, or the last of
/// the bends after it about its axis, [`run_through`], turned with it as one): each part's body
/// and its walls for each of those pieces, [`Wall::OnAxis`] where that side has none of a
/// segment, ranked 1 on the side nearer the path, 2 past the axis.
#[allow(clippy::too_many_arguments)]
fn sides(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    bend: &Bend,
    through: usize,
    basis: &mut Option<Basis>,
    removed: &mut Vec<Removed>,
    cx: &mut Cx<'_>,
) -> Result<Vec<(u8, Part)>, MakeError> {
    let res = cx.doc.resolution();
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let last = through + 1 == joints.len();
    let zone = res.zone().mm();
    // one bend round the whole of a closed path (as the walls read it, `Cap::Walls`' whole)
    let whole = path.is_closed(res) && joints.len() == 1;
    // the whole path one turn about one axis (PF3238): its sides meet only along the axis
    let lone = bend.piece == 0
        && last
        && super::walls::lone_axis(path, false, zone, lever(profile)).is_some();
    // a cap at one end of the run, a stretch at the other (PF3340)
    let end = matches!(
        super::walls::capped(path, false, zone, lever(profile)).get(bend.piece),
        Some(super::walls::Cap::End { .. })
    );
    // the run's whole turn: its pieces turn one way about one axis
    let turn: f64 = joints
        .get(bend.piece..=through)
        .unwrap_or_default()
        .iter()
        .map(|(p, _)| match *p {
            Piece::Arc { angle, .. } => angle.abs(),
            _ => 0.0,
        })
        .sum();
    let tight = || {
        MakeError::Refused(Refusal::TightArc {
            piece: bend.piece,
            radius: bend.radius,
            reach: bend.reach,
        })
    };
    let (frame, _, outer, holes) = carried(profile, plane, path, bend)?;
    let centre = frame.origin();
    // PF3488: a lone bend's tip past the axis thinner than the resolution is gone (`tips`)
    let (outer, slots) = if lone {
        let (outer, slots, gone) = tips(&outer, turn, zone);
        let slots = (!gone.is_empty()).then_some(slots);
        removed.extend(gone);
        (outer, slots)
    } else {
        (outer, None)
    };
    let mapped = Region::new(outer, holes, res)?;
    let drawn = Drawn::of(profile, plane, path, bend, &frame)?;
    let seen = drawn.seen(zone);
    let mut out = Vec::new();
    for sign in [-1.0, 1.0] {
        let near = sign < 0.0;
        let cut = pieces_at_axis(&mapped, near, bend, profile, cx)?;
        let cut = match &slots {
            Some(slots) => resourced(cut, slots),
            None => cut,
        };
        // a lone bend's side past the axis, turned less than half way: a fin within its reach
        // of the axis, thinner than the resolution or a hair off the near side (`Fin`)
        // nothing past the axis is left by the cut: the arrangement read it all as within the
        // resolution of the axis (its crossings of the axis one place) and moved it there
        // (with no part past the axis, as where `tips` took it, nothing is dropped)
        if !near && cut.is_empty() {
            let r = dropped(&mapped, turn, zone)?;
            if r.area > 0.0 {
                removed.push(r);
            }
            continue;
        }
        // past a half turn a lone bend's fin under the zone is gone too: it lies within its
        // reach of the axis wherever it turns (PF3400)
        let thin = lone && bend.reach - bend.radius < zone;
        // PF3544: past a half turn the side past the axis of a lone bend, where the near
        // side mirrored covers it ([`covered`]), lies inside the near side over the first
        // `turn - pi` of its turn (turned by `t` it stands in the half plane `t + pi`, the
        // near side's at `t - pi`): only its last `2 pi - turn`, from the near side's end
        // cap round to its start cap, adds material. Turned whole (main's route, the pin's),
        // it builds Full clean wherever it stands more than the zone off both of the near
        // side's caps; where it stands within the zone of one ([`thin_at_a_cap`], decided
        // up front), its own revolve refused (`Refusal::Turn`, near a whole turn) or the
        // union left the sliver by the near side's start cap undecided (just past a half
        // turn). There, and only there, it is turned over that wedge alone, as a closed fin
        // is, its caps face to face inside the near side's, and is gone where that wedge is
        // thinner than the resolution (`Fin::of` at the wedge's angle).
        // perf: one planar difference per such side ([`covered`]), only where it is thin
        let wedge = !near
            && lone
            && turn > PI
            && turn < TAU
            && thin_at_a_cap(&cut, turn, (centre - Point3::ORIGIN).length(), zone)?
            && covered(&mapped, &cut, res, cx)?;
        let fin = if wedge {
            match Fin::of(
                &cut,
                TAU - turn,
                (centre - Point3::ORIGIN).length(),
                (zone, lone),
            )? {
                gone @ Fin::Gone(_) => gone,
                // its caps lie in the near side's planes: no crevice to close
                Fin::Closed(_) | Fin::Stands => Fin::Stands,
            }
        } else if near || !(lone || end) || (turn >= PI && !thin) {
            Fin::Stands
        } else {
            Fin::of(&cut, turn, (centre - Point3::ORIGIN).length(), (zone, lone))?
        };
        match fin {
            Fin::Gone(r) => {
                removed.push(r);
                continue;
            }
            Fin::Closed(r) => removed.push(r),
            Fin::Stands => {}
        }
        // a closed fin the near side does not cover across the axis at every height
        // (bendband-review-1 FIX 1): only where both caps stand opposite is the gap the
        // crevice; past the near side's reach the far side's caps face the outside, and the
        // whole far side turned round to the near side's caps would add material there. Not
        // built: refused by name (main's union there was testkit-unclean)
        if let Fin::Closed(_) = fin
            && !covered(&mapped, &cut, res, cx)?
        {
            return Err(tight());
        }
        let closed = wedge || matches!(fin, Fin::Closed(_));
        // PF3400: the near side of a lone bend whose circle crosses its axis by under the
        // zone keeps the whole circle (the cut reads the lens as on the axis): cut it off
        // perf: the lens cut and the exact spindle pieces it leads to about double the op of
        // the horn torus main swept these with (4.8M -> 9.5M instructions, R100 r5 half turn)
        let cut = if near && lone && bend.lens_under_zone(profile, zone) {
            cut.into_iter()
                .map(|p| lens_cut(p, res))
                .collect::<Result<Vec<_>, _>>()?
        } else {
            cut
        };
        for piece in cut {
            let Some(src) = piece.sources else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            // a cubic or a Bezier was cut as chords and put back exact: the side owes the
            // arrangement's proof (`scx_planar::CHORDED`), recorded on the sweep
            if piece.basis.is_some() {
                *basis = piece.basis;
            }
            let piece_joins = side_joins(profile, joins, &piece.region, &src);
            let (made, left) = revolve_joined_noted(
                &piece.region,
                &piece_joins,
                &frame,
                if whole {
                    // round the whole of a closed path each side turns all the way, as
                    // SolidCraft's `swept_run` revolves it by the turn up to a whole one
                    Turn::Full
                } else if closed {
                    // from the near side's end cap round to its start cap
                    Turn::Partial {
                        from: turn - PI,
                        to: PI,
                    }
                } else {
                    Turn::Partial {
                        from: 0.0,
                        to: turn,
                    }
                },
                Arcs::Join,
                Notes::Caller(&seen),
                cx,
            )?;
            let walls = named_walls(profile, &src, &made.faces.walls)?;
            // what its walls leave out of the segments as drawn (PF7446)
            let angle = if whole {
                TAU
            } else if closed {
                TAU - turn
            } else {
                turn
            };
            removed.extend(drawn.left_out(&piece.region, &src, angle, zone));
            removed.extend(left);
            out.push((
                if near { 1 } else { 2 },
                Part {
                    body: made.body,
                    walls: Vec::new(),
                    // at an end of the path both sides' caps there are the sweep's: the unions keep
                    // what is left of each (none where a stretch buries it, one face where the two
                    // merge across the axis, one each round a lone bend turned at most half way,
                    // whose sides meet only along the axis: PF3238)
                    // (a closed fin's start cap lies in the sweep's end plane, its end cap in
                    // the start plane; round a closed path no piece is at an end)
                    start: if bend.piece == 0 && !path.is_closed(res) {
                        if closed {
                            made.faces.end
                        } else {
                            made.faces.start
                        }
                        .into_iter()
                        .collect()
                    } else {
                        Vec::new()
                    },
                    end: if last && !path.is_closed(res) {
                        if closed {
                            made.faces.start
                        } else {
                            made.faces.end
                        }
                        .into_iter()
                        .collect()
                    } else {
                        Vec::new()
                    },
                    loose: (bend.piece..=through).map(|k| (k, walls.clone())).collect(),
                    at_corners: Vec::new(),
                    // what the revolution left out is in `removed`
                    warnings: Vec::new(),
                },
            ));
        }
    }
    Ok(out)
}

/// PF3544 review: whether a lone bend's side past the axis `cut`, turned whole through
/// `turn` (a half turn to a whole one) about a centre `size` from the origin, stands within
/// the zone of one of the near side's caps, decided from its box before any turn:
/// - its own caps lie `turn - pi` inside the near side's (its start cap short of the near
///   side's end cap, its end cap past the near side's start cap); its points `e` from the
///   axis (the box's reach) stand at most `e sin(turn - pi)` off those planes (up to a right
///   angle; `e` after), as [`Fin::of`]'s slab reads a fin, here within the zone past the
///   placement's rounding: the union left such a sliver by the near side's start cap
///   undecided (just past a half turn);
/// - what it adds between the near side's caps, the wedge of `2 pi - turn`, is thinner than
///   the resolution ([`Fin::thin`]): gone (12-12), where its own revolve whole refused
///   (`Refusal::Turn`, `(2 pi - turn) e` under the zone, which the ball's bound is under).
///
/// Either way the side is turned as the wedge it adds ([`sides`]). A half turn exactly is
/// whole (the caller's `turn > pi`): its caps lie on the near side's, which the union
/// takes as one face, as main and the pin build it.
fn thin_at_a_cap(
    cut: &[scx_planar::RegionPiece],
    turn: f64,
    size: f64,
    zone: f64,
) -> Result<bool, MakeError> {
    let mut e = 0.0_f64;
    for piece in cut {
        for g in core::iter::once(piece.region.outer())
            .chain(piece.region.holes())
            .flat_map(scx_planar::Loop::segments)
        {
            e = e.max(
                g.bounds()
                    .ok_or(MakeError::Defect(Defect::Interval))?
                    .max()
                    .x,
            );
        }
    }
    let round = Fin::rounding(size, e);
    Ok(e * fmath::sin((turn - PI).min(FRAC_PI_2)) <= zone + round
        || Fin::thin(e, TAU - turn, round, zone))
}

/// A lone bend's near side `piece` ([`Bend::lens_under_zone`]) whose outer loop is still the
/// whole profile circle, crossing the axis (`x = 0` in the side's frame, the side at `x < 0`)
/// by `e` under the zone, cut along the axis instead: the circle's arc on the near side, from
/// where it crosses the axis above its centre round to where it crosses below (the outer loop
/// counter-clockwise, as the circle is), then the line back up the axis. Each crossing is
/// `s = sqrt(e (2 rho - e))` from the centre's height, `e` from `rho + x` of the centre
/// exactly. The arc keeps the circle's sources (its wall), the line has none (on the axis it
/// sweeps nothing). The cut may leave the circle as its arcs all round, met where the cut's
/// line touched it (the planar boolean keeps a vertex there, as the pin's does: PF4794); they
/// are read as the circle. A piece already cut, or another, is as it was.
fn lens_cut(
    piece: scx_planar::RegionPiece,
    res: Resolution,
) -> Result<scx_planar::RegionPiece, MakeError> {
    let Some((centre, radius, sense)) = whole_circle(piece.region.outer().segments(), res) else {
        return Ok(piece);
    };
    let e = radius + centre.x;
    let past = e > 0.0;
    if !past {
        return Ok(piece);
    }
    let s = (e * (2.0 * radius - e)).sqrt();
    let (up, down) = (
        Point2::new(0.0, centre.y + s),
        Point2::new(0.0, centre.y - s),
    );
    let outer = vec![
        Segment::arc(centre, up, down, sense),
        Segment::line(down, up),
    ];
    let holes = piece
        .region
        .holes()
        .iter()
        .map(|h| h.segments().to_vec())
        .collect();
    let region = Region::new(outer, holes, res)?;
    if region.outer_reversed() || region.holes_reversed().iter().any(|&r| r) {
        return Err(MakeError::Defect(Defect::Interval));
    }
    let sources = piece.sources.map(|mut src| {
        // the arc is a part of the circle, no longer the whole of it; it names what the
        // circle's arcs named
        let mut circle: Vec<scx_planar::SegmentSource> = src.outer.drain(..).flatten().collect();
        for c in &mut circle {
            c.whole = false;
        }
        circle.sort_unstable();
        circle.dedup();
        src.outer = vec![circle, Vec::new()];
        src
    });
    Ok(scx_planar::RegionPiece {
        region,
        sources,
        ..piece
    })
}

/// The circle `segs` is all round: one circle, or arcs of one circle (one sense, centres and
/// radii within the zone) each starting where the one before ends; its centre, radius and
/// sense (the first arc's).
fn whole_circle(segs: &[Segment], res: Resolution) -> Option<(Point2, f64, scx_planar::Sense)> {
    let zone = res.zone().mm();
    match *segs {
        [
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            },
        ] => Some((centre, radius, sense)),
        [
            Segment::Arc {
                centre,
                start,
                sense,
                ..
            },
            ..,
        ] => {
            let radius = (start - centre).length();
            let n = segs.len();
            segs.iter()
                .zip(segs.iter().cycle().skip(1))
                .take(n)
                .all(|(a, b)| match *a {
                    Segment::Arc {
                        centre: c,
                        start: s,
                        sense: w,
                        ..
                    } => {
                        w == sense
                            && (c - centre).length() <= zone
                            && ((s - c).length() - radius).abs() <= zone
                            && (a.end() - b.start()).length() <= zone
                    }
                    _ => false,
                })
                .then_some((centre, radius, sense))
        }
        _ => None,
    }
}

/// Whether a closed fin's side past the axis, `far` (the cut's pieces), lies within the near
/// side mirrored across the axis (`x` to `-x` in the side's frame): at each height the near
/// side reaches across the axis at least as far as the far side does, so every point of the
/// far side's caps stands opposite the near side's and the gap between them is the crevice
/// [`Fin::Closed`] closes (bendband-review-1 FIX 1: an L whose near side is narrower than its
/// far side is not covered). Decided exactly by the planar difference being empty.
fn covered(
    mapped: &Region,
    far: &[scx_planar::RegionPiece],
    res: Resolution,
    cx: &mut Cx<'_>,
) -> Result<bool, MakeError> {
    let mirror = super::placed::mirrored(mapped, res, |_| {
        MakeError::Unsupported(Unsupported::BendCut(RegionBooleanError::Undecided))
    })?;
    let regions: Vec<&Region> = far.iter().map(|p| &p.region).collect();
    let mut budget = cx.budget();
    // perf: one planar difference per closed fin
    let left = scx_planar::boolean_chorded(
        &regions,
        &[&mirror],
        RegionOp::Subtract,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(|e| match e {
        RegionBooleanError::Stopped => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::BendCut(e)),
    })?;
    Ok(left.is_empty())
}

/// PF3488: a lone bend's profile with a tip past the axis, one vertex `v` there between two
/// lines from the near side, crossing the axis at `p` and `q`: the tip is the triangle
/// `p v q`, as wide anywhere as its inscribed circle, `4 x area / perimeter` across. The
/// meridian section through any point of its sweep is the triangle (or, past a half turn,
/// the triangle and the near side opposite it), so a ball as wide as the zone fits in the
/// swept tip only where a disc that wide fits in the triangle: under the zone the swept tip
/// is thinner than the resolution at every point, gone (12-12 ruling; [`Removal::Opened`],
/// warned). Where the turn at `v` goes against the loop's sense (a notch: `v` reflex) the
/// triangle is empty space and `p q` fills it, so the record is [`Removal::Closed`] (PF4195);
/// the body and the bound are the same. The cut along the axis could not have told the tip's sides from it (they are
/// within the zone of the axis between the crossings: `Undecided`), so the profile's tip
/// gives way to the segment `p q` on the axis before the cut, and the near side keeps its
/// own lines as far as `p` and `q` exactly. Turned through `turn` at most `x` (`v`'s
/// distance) from the axis, the tip sweeps at most `turn x area`: the record's bound, over
/// the tip's `area`. Crossings within the zone of each other are one place on the axis,
/// left to the cut and [`dropped`] (bend-review-3 F3). Where the stretch `p q` ends within the
/// zone of the near side's line before it, that line runs on to its end instead, and the corner
/// it passes over and the sliver with it are a second record (PF4409, PF4453,
/// [`Removal::Collapsed`]). With the loop, for each of its
/// segments the profile segment it lies on (`None`: on the axis) and whether it is the
/// whole of it.
fn tips(outer: &[Segment], turn: f64, zone: f64) -> (Vec<Segment>, Slots, Vec<Removed>) {
    let n = outer.len();
    // the loop's sense, as `loop_orientation` proves it (undecided: a loop with no area to
    // speak of, whose tips read as convex, the record's earlier kind)
    let ccw = scx_planar::loop_orientation(outer).unwrap_or(true);
    let at = |j: usize| -> Option<(Point2, Point2, Removed, Option<Removed>)> {
        let (Some(before @ Segment::Line { .. }), Some(after @ Segment::Line { .. })) =
            (outer.get((j + n - 1) % n), outer.get(j))
        else {
            return None;
        };
        let (a, v, b) = (before.start(), after.start(), after.end());
        if !(v.x > 0.0 && a.x < 0.0 && b.x < 0.0) {
            return None;
        }
        // where the line from `u` on the near side to `v` crosses the axis
        let cross = |u: Point2| Point2::new(0.0, u.y + (v.y - u.y) * (-u.x / (v.x - u.x)));
        let (p, q) = (cross(a), cross(b));
        let pq = (q.y - p.y).abs();
        let side = |u: Point2| fmath::hypot(v.x - u.x, v.y - u.y);
        let area = 0.5 * v.x * pq;
        let across = 4.0 * area / (side(p) + side(q) + pq);
        // the turn at `v` against the loop's sense is a reflex corner (a notch): the triangle
        // `p v q` is empty space and the segment `p q` fills it, a gap closed, not a tip opened
        let turn_at_v = (v.x - a.x) * (b.y - v.y) - (v.y - a.y) * (b.x - v.x);
        let how = if (turn_at_v > 0.0) == ccw {
            Removal::Opened
        } else {
            Removal::Closed
        };
        (pq >= zone && across < zone).then(|| {
            let removed = Removed {
                how,
                area,
                bound: turn * area * v.x,
                owed: None,
            };
            // PF4409, PF4453: the cut keeps the near side as a loop counterclockwise, from `a`
            // through `p` and `q` to `b` where the profile runs that way, else from `b`
            // through `q` and `p` to `a`. Where the stretch `p q` ends within the zone of the
            // line before it (`u` to `from`: [`within_zone_of`]), a stretch at the zone across
            // a tip edge 9.5 degrees off the axis's normal, it is no wall the body can keep
            // (one zone wide: `EdgeTooShort` on the turned edge, or faces whose crossing the
            // check cannot settle): the near side runs from `u` straight to `to`, its corner at
            // `from` moving onto that line, under the zone, and the sliver between goes with
            // it. The pin refuses these tips; the trace joined them so until PF4453 made its
            // join the pin's (half a degree), and here the cut does it itself. That triangle
            // `u from to` is recorded as collapsed, its bound its area turned at most `|u.x|`
            // from the axis (Pappus, its farthest point).
            let (u, from, to) = if ccw { (a, p, q) } else { (b, q, p) };
            let sliver = within_zone_of((u, from), to, zone).then(|| {
                let area =
                    0.5 * ((from.x - u.x) * (to.y - u.y) - (from.y - u.y) * (to.x - u.x)).abs();
                Removed {
                    how: Removal::Collapsed,
                    area,
                    bound: turn * area * u.x.abs(),
                    owed: None,
                }
            });
            (p, q, removed, sliver)
        })
    };
    let found: Vec<_> = (0..n).map(at).collect();
    let mut segs = Vec::with_capacity(n + 2);
    let mut slots = Vec::with_capacity(n + 2);
    let mut removed = Vec::new();
    for (j, g) in outer.iter().enumerate() {
        let next = found.get((j + 1) % n).and_then(Option::as_ref);
        let here = found.get(j).and_then(Option::as_ref);
        if let Some(&(p, q, r, sliver)) = here {
            // the stretch on the axis, unless the near side's corner collapsed over it
            if sliver.is_none() {
                segs.push(Segment::line(p, q));
                slots.push((None, false));
            }
            removed.push(r);
            removed.extend(sliver);
        }
        // the near side's segment from the tip's far crossing (`p` where its corner at `q`
        // collapsed, running clockwise) and to its near crossing (`q` where its corner at `p`
        // collapsed, counterclockwise)
        let start = here.map_or_else(
            || g.start(),
            |&(p, q, _, sliver)| if sliver.is_some() && !ccw { p } else { q },
        );
        let end = next.map_or_else(
            || g.end(),
            |&(p, q, _, sliver)| if sliver.is_some() && ccw { q } else { p },
        );
        if here.is_some() || next.is_some() {
            segs.push(Segment::line(start, end));
            slots.push((Some(j), false));
        } else {
            segs.push(*g);
            slots.push((Some(j), true));
        }
    }
    (segs, slots, removed)
}

/// Whether `to` lies within `zone` of the line through `line`, on its far side from
/// `line.0` (the stretch from `line.1` to `to` running on the line's way): where [`tips`]'
/// stretch on the axis ends that near the near side's line before it.
fn within_zone_of(line: (Point2, Point2), to: Point2, zone: f64) -> bool {
    let (dx, dy) = (line.1.x - line.0.x, line.1.y - line.0.y);
    let (ex, ey) = (to.x - line.1.x, to.y - line.1.y);
    let n = fmath::hypot(dx, dy);
    dx * ex + dy * ey > 0.0 && ((to.x - line.0.x) * dy - (to.y - line.0.y) * dx).abs() / n <= zone
}

/// For each segment of a loop [`tips`] made, the profile segment it lies on (`None`: on the
/// axis) and whether it is the whole of it.
type Slots = Vec<(Option<usize>, bool)>;

/// The cut's pieces with their sources on the profile's outer loop read through `slots`
/// ([`tips`]): a segment on the axis comes from the other operand only.
fn resourced(
    cut: Vec<scx_planar::RegionPiece>,
    slots: &[(Option<usize>, bool)],
) -> Vec<scx_planar::RegionPiece> {
    cut.into_iter()
        .map(|mut piece| {
            if let Some(src) = piece.sources.as_mut() {
                for from in src.outer.iter_mut().chain(src.holes.iter_mut().flatten()) {
                    from.retain_mut(|s| {
                        if s.operand != Which::A || s.in_loop != LoopId::Outer {
                            return true;
                        }
                        match slots.get(s.segment).copied() {
                            Some((Some(k), whole)) => {
                                s.segment = k;
                                s.whole &= whole;
                                true
                            }
                            _ => false,
                        }
                    });
                }
            }
            piece
        })
        .collect()
}

/// What the cut leaves out where it keeps nothing of the profile past the axis (bend-review-3
/// F3: a tip whose edges run almost along the axis's normal, `1.2e-5` past it, its two
/// crossings `2e-7` apart, one place at the resolution; PF3400: a circle's lens past a lone
/// bend's axis, thinner than the resolution, on a mirrored bend): the profile as if each part
/// past the axis (`x > 0` in the side's frame, `x` its distance) were moved square onto it,
/// as the cut's merged crossing stands there. A line ending at a vertex past the axis moves
/// by a sliver no thicker than `x |sin a|` (`a` between the line and the move), thinning to
/// its far end; a curve whose box reaches past the axis by `x` (an end there or not) by one
/// no thicker than `x` (`sin a` 1). Turned through `turn` at most `R` from the axis (the
/// segment's farther end, or its box's farther side, `x` more) it sweeps at most
/// `turn R l |sin a|` (`l` a line's length, a curve's box's diagonal), and the sliver (at most
/// `l x |sin a|` of the profile) at most that times `x`: the record's area and bound, as
/// `walls::collapsed` reads a vertex turned in place ([`Removal::Collapsed`]). Every sliver
/// is thinner than the zone, or the cut moved what it may not: [`Unsupported::BendCut`]
/// undecided, by name.
fn dropped(mapped: &Region, turn: f64, zone: f64) -> Result<Removed, MakeError> {
    let mut area = 0.0;
    let mut bound = 0.0;
    let undecided = || MakeError::Unsupported(Unsupported::BendCut(RegionBooleanError::Undecided));
    // one sliver `x` thick at most, `l` long, turned at most `r` from the axis
    let mut sliver = |x: f64, r: f64, l: f64, sin: f64| {
        let thick = x * sin;
        if thick.is_nan() || thick >= zone {
            return Err(undecided());
        }
        let a = turn * r * l * sin;
        area += a;
        bound += a * x;
        Ok(())
    };
    for lp in core::iter::once(mapped.outer()).chain(mapped.holes()) {
        for g in lp.segments() {
            if let Segment::Line { .. } = g {
                for (v, far) in [(g.start(), g.end()), (g.end(), g.start())] {
                    if v.x <= 0.0 {
                        continue;
                    }
                    let (dx, dy) = (far.x - v.x, far.y - v.y);
                    let l = fmath::hypot(dx, dy);
                    let sin = if l > 0.0 {
                        (dy.abs() / l).min(1.0)
                    } else {
                        1.0
                    };
                    sliver(v.x, v.x.abs().max(far.x.abs()) + v.x, l, sin)?;
                }
            } else {
                // a curve by its box, never smaller than it: past the axis wherever its box
                // is, an end there or not (sweep-bend-fix-1 FIX 2: a circle's lens past the
                // axis, its one end on the near side, was not counted)
                let b = g.bounds().ok_or(MakeError::Defect(Defect::Interval))?;
                let (lo, hi) = (b.min(), b.max());
                if hi.x <= 0.0 {
                    continue;
                }
                let l = fmath::hypot(hi.x - lo.x, hi.y - lo.y);
                sliver(hi.x, lo.x.abs().max(hi.x) + hi.x, l, 1.0)?;
            }
        }
    }
    Ok(Removed {
        how: Removal::Collapsed,
        area,
        bound,
        owed: None,
    })
}

/// A lone bend's side past the axis turned through `turn` less than half way: a fin of the
/// profile's part past the axis, within its reach `e` of the axis, meeting the near side
/// only along the axis (the two are two solids there, PF3238). Read up front from the cut's
/// boxes ([`Segment::bounds`], never smaller than the curves), so decided before anything is
/// revolved (12-12 rulings: what is thinner than the resolution is gone, and says so; nothing
/// at or above it is removed, 12-10 (e)).
#[derive(Clone, Copy)]
enum Fin {
    /// Neither below: swept as it is.
    Stands,
    /// The fin lies in the sector of radius `e` and angle `turn` about the axis, times its
    /// extent `h` along the axis. The largest ball that sector holds (the 12-12 one measure:
    /// a solid's thickness is its largest inscribed ball's diameter) is `2 e s / (1 + s)`
    /// across, `s = sin(turn / 2)` (the circle touching both radii and the arc), `e` from a
    /// half turn on (a half disc and more). Under the zone past the placement's rounding the
    /// fin is thinner than the resolution at every point (PF3489; the slab `e sin(turn)`, wider,
    /// left such fins standing; it still decides within the rounding of the zone). It is gone
    /// ([`Removal::Opened`]: a solid with the outside on every side), over the area `e h` it
    /// projects on a cap, bound by the sector's volume `turn r^2 h / 2`, `r` the reach `e`
    /// past the rounding.
    Gone(Removed),
    /// Turned past a right angle and standing (its ball at least the zone), each of its caps
    /// stands from the near side's cap across
    /// the axis (in one plane with it at the start or end) by the angle `pi - turn`: the
    /// crevice between them, in the sector of that angle and radius `e`, lies within
    /// `e sin(pi - turn)` of the near cap's plane. Under the zone it is a gap thinner than
    /// the resolution between the two, closed ([`Removal::Closed`]): the side past the axis
    /// turns from the near side's end cap round to its start cap, the two then one solid
    /// meeting face to face in those planes. Area `2 e h`, bound that times `e sin(pi - turn)`.
    /// Only where the near side mirrored across the axis covers the far side ([`covered`]);
    /// else [`Refusal::TightArc`].
    Closed(Removed),
}

impl Fin {
    /// The fin of a lone bend's side past the axis (`lone`), or the side past the axis of a
    /// bend with a cap at one end (`!lone`, [`super::walls::Cap::End`], PF3340): that side
    /// stands (the stretch at its other end takes what it covers), but where it reaches the
    /// zone only to the placement's rounding its cap's edges there are not provably longer
    /// than the zone either, so it is undecided by name as a lone bend's fin there is.
    fn of(
        cut: &[scx_planar::RegionPiece],
        turn: f64,
        size: f64,
        (zone, lone): (f64, bool),
    ) -> Result<Self, MakeError> {
        // the far side's box: x from the axis outward, y along it
        let (mut e, mut lo, mut hi) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
        // the reach of its own points (nine along each segment), under the box's
        let mut at = 0.0_f64;
        for piece in cut {
            let segs = core::iter::once(piece.region.outer())
                .chain(piece.region.holes())
                .flat_map(scx_planar::Loop::segments);
            for g in segs {
                let b = g.bounds().ok_or(MakeError::Defect(Defect::Interval))?;
                e = e.max(b.max().x);
                at = (0..=8).fold(at, |m, k| m.max(g.point_at(f64::from(k) / 8.0).x));
                lo = lo.min(b.min().y);
                hi = hi.max(b.max().y);
            }
        }
        if cut.is_empty() {
            return Ok(Self::Stands);
        }
        let h = hi - lo;
        let round = Self::rounding(size, e);
        // its thickness per unit reach by the slab `sin(turn)` its sector lies in (up to a
        // right angle; its reach after); a side past a capped bend's axis lies across its cap:
        // its edges there are its width
        let slab = if lone {
            fmath::sin(turn.min(FRAC_PI_2))
        } else {
            1.0
        };
        // the record's bound the sector out to the reach past the rounding
        if lone && Self::thin(e, turn, round, zone) {
            let reach = e + round;
            return Ok(Self::Gone(Removed {
                how: Removal::Opened,
                area: e * h,
                bound: 0.5 * turn * reach * reach * h,
                owed: None,
            }));
        }
        // within the rounding of that line, or past it, it is read by the slab as before
        // PF3489: standing where its points reach the zone by it, past the rounding, else
        // undecided by name, its own edges not provably longer (not swept into a short edge).
        // The ball does not refuse it: within the rounding of the zone it is neither provably
        // gone nor provably standing, and the slab built such fins Full clean (bend-fin-review-1)
        if at * slab - round <= zone {
            return Err(MakeError::Unsupported(Unsupported::BendCut(
                RegionBooleanError::Undecided,
            )));
        }
        let gap = e * fmath::sin(PI - turn);
        if lone && turn > FRAC_PI_2 && gap < zone {
            let area = 2.0 * e * h;
            return Ok(Self::Closed(Removed {
                how: Removal::Closed,
                area,
                bound: area * gap,
                owed: None,
            }));
        }
        Ok(Self::Stands)
    }

    /// The rounding of a side's placement about the centre at `size`, its reach `e`, as
    /// `walls::rail_width` counts it.
    fn rounding(size: f64, e: f64) -> f64 {
        32.0 * gamma(32) * (size + e) + UNDERFLOW_ROOT
    }

    /// Whether a lone bend's fin reaching `e` past the axis, turned through `turn`, is
    /// thinner than the resolution ([`Fin::Gone`]): its thickness per unit reach by the
    /// largest ball its sector holds, under the zone past the placement's rounding `round`
    /// (bend-fin-review-1: a far frame's fin at the zone read just under it), or by the
    /// slab `sin(turn)` its sector lies in (up to a right angle), wider (as before PF3489;
    /// its ball is then under the zone too).
    fn thin(e: f64, turn: f64, round: f64, zone: f64) -> bool {
        let s = fmath::sin(0.5 * turn.min(PI));
        e * (2.0 * s / (1.0 + s)) + round < zone || e * fmath::sin(turn.min(FRAC_PI_2)) < zone
    }
}

/// The runs `joins` asks for (as given to the profile's [`Region::new`]) carried onto one
/// side `region` of the cut, by its segments' `sources` (PF2617), as given to the side's
/// [`Region::new`]: side segment `j` goes on the curve of the side segment before it where each
/// is the whole or a cut part of exactly one profile segment, of one loop, the two coming one
/// after the other there (the side runs each loop as the profile stores it, so the other way
/// round from the given order where the profile turned the loop) and their joint asked, both
/// free-form of one degree ([`one_curve_kinds`], the sweep's rule). A run the axis cuts keeps
/// its parts on each side; nothing joins across the axis, where the side's loop runs along
/// the cut.
pub(super) fn side_joins(
    profile: &Region,
    joins: &[Vec<bool>],
    region: &Region,
    sources: &scx_planar::Sources,
) -> Vec<Vec<bool>> {
    if !joins.iter().flatten().any(|&j| j) {
        return Vec::new();
    }
    // each profile loop's segment count and whether the profile turned it
    let loops: Vec<(usize, bool)> = crate::extrude::loops_of(profile)
        .map(|(l, turned, _)| (l.segments().len(), turned))
        .collect();
    let one = |from: &[scx_planar::SegmentSource]| -> Option<(usize, usize)> {
        let mut it = from.iter().filter(|s| s.operand == Which::A);
        let s = it.next()?;
        if it.next().is_some() {
            return None;
        }
        let at = match s.in_loop {
            LoopId::Outer => 0,
            LoopId::Hole(h) => h + 1,
        };
        Some((at, s.segment))
    };
    let asked = |at: usize, k: usize| joins.get(at).and_then(|l| l.get(k)).copied() == Some(true);
    let srcs = core::iter::once(&sources.outer).chain(sources.holes.iter());
    crate::extrude::loops_of(region)
        .zip(srcs)
        .map(|((lp, side_turned, _), src)| {
            let segs = lp.segments();
            let n = segs.len();
            let stored: Vec<bool> = (0..n)
                .map(|j| {
                    let b = (j + n - 1) % n.max(1);
                    let (Some(here), Some(before)) = (src.get(j), src.get(b)) else {
                        return false;
                    };
                    let (Some((at, k)), Some((at_b, kb))) = (one(here), one(before)) else {
                        return false;
                    };
                    let Some(&(m, turned)) = loops.get(at) else {
                        return false;
                    };
                    // the joint between given segments `kb` and `k`, at the start of the
                    // later one in the given order
                    let joint = if turned {
                        (kb == (k + 1) % m.max(1)).then_some(kb)
                    } else {
                        (k == (kb + 1) % m.max(1)).then_some(k)
                    };
                    n > 1
                        && m > 1
                        && at == at_b
                        && joint.is_some_and(|g| asked(at, g))
                        && segs
                            .get(b)
                            .zip(segs.get(j))
                            .is_some_and(|(s, t)| one_curve_kinds(s, t))
                })
                .collect();
            // the side's stored order back to the order its region was given the loop
            (0..n)
                .map(|g| {
                    let k = if side_turned { (n - g) % n.max(1) } else { g };
                    stored.get(k).copied().unwrap_or(false)
                })
                .collect()
        })
        .collect()
}

/// One segment's walls on the pieces that name it, as one: their faces in order, each once
/// (pieces of one run of a circle revolve to one face, [`ArcRuns::Join`](crate::extrude)),
/// [`Wall::Split`] for two, [`Wall::Pieces`] past two; on the axis where none has a face but
/// one lies on it; [`Wall::Buried`] where none has a face.
fn joined(ws: &[Wall]) -> Wall {
    let faces: Vec<FaceId> = ws.iter().flat_map(Wall::faces).collect();
    if faces.is_empty() && ws.contains(&Wall::OnAxis) {
        return Wall::OnAxis;
    }
    super::cornered::wall_of(faces)
}

/// The walls a bend's sides name, merged ([`joined`]): a segment's faces on the sides that
/// keep one, the nearer side's first, any number of them (the pin's `halves_across`, PF4794);
/// [`Wall::Buried`] where no side keeps a face (every segment has a part on some side);
/// `None` where there are no sides.
fn merged(sides: &[Vec<Vec<Option<Wall>>>]) -> Option<Vec<Vec<Wall>>> {
    let first = sides.first()?;
    let walls = first
        .iter()
        .enumerate()
        .map(|(l, lp)| {
            (0..lp.len())
                .map(|k| {
                    let ws: Vec<Wall> = sides
                        .iter()
                        .filter_map(|s| s.get(l).and_then(|lp| lp.get(k)).cloned().flatten())
                        .collect();
                    joined(&ws)
                })
                .collect()
        })
        .collect();
    Some(walls)
}

/// The pieces after `i` the reached bend there turns with as one: the last piece of its run,
/// each a reached bend turning the same way about the one axis line of piece `i`
/// ([`super::walls::one_axis_run`], the drifts summed along the run).
fn run_through(
    bends: &[Option<Bend>],
    joints: &[(Piece, f64)],
    i: usize,
    (zone, reach): (f64, f64),
) -> usize {
    let Some((first, _)) = joints.get(i) else {
        return i;
    };
    let Some(k0) = turning_axis(first) else {
        return i;
    };
    let same_way = joints
        .iter()
        .enumerate()
        .skip(i + 1)
        .take_while(|(k, (p, _))| {
            bends.get(*k).is_some_and(Option::is_some)
                && turning_axis(p).is_some_and(|k1| k0.dot(k1) > 0.0)
        })
        .map(|(_, (p, _))| p);
    i + super::walls::one_axis_run(first, same_way, zone, reach)
}

/// [`Refusal::TightArc`] at the first of two runs of reached bends that follow each other
/// with no stretch between (PF3254) where a profile segment other than a line crosses either
/// one's axis ([`Bend::cuts_a_curve`]), decided before anything is swept. Their sides' walls
/// are then spindle pieces that touch each other tangentially where the runs meet, which
/// the union and the check do not yet decide (bend-review-1 V8, the disc S: the check's
/// surface pair is undecided there; with unequal radii the union refuses `CornerJoin`): the
/// pin's answer and main's (row PF3280).
fn refuse_curves_round_bends_in_a_row(
    profile: &Region,
    bends: &[Option<Bend>],
    joints: &[(Piece, f64)],
    zone: f64,
) -> Result<(), MakeError> {
    let mut i = 0;
    let mut before: Option<&Bend> = None;
    while i < bends.len() {
        let Some(Some(bend)) = bends.get(i) else {
            before = None;
            i += 1;
            continue;
        };
        if let Some(b) = before
            && (b.cuts_a_curve(profile, zone) || bend.cuts_a_curve(profile, zone))
        {
            return Err(MakeError::Refused(Refusal::TightArc {
                piece: b.piece,
                radius: b.radius,
                reach: b.reach,
            }));
        }
        before = Some(bend);
        i = run_through(bends, joints, i, (zone, lever(profile))) + 1;
    }
    Ok(())
}

/// [`Unsupported::WallsBesideAxis`] at the first bend between two lines that is not reached and
/// whose profile passes its axis all the same, within the zone, by a line slanted to the axis that
/// runs on past it by more ([`mitred::slants_past`]). The walls would turn the line's end in place
/// and it would stand off the line's own walls by over the resolution (rows `PF5371`, `PF6903`: a
/// pointed bar's tip, a pcurve off its surface); mitred, its far side would be thinner than the
/// resolution.
fn refuse_slants_in_place(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    (reached, mitres): (&[Option<Bend>], &[Option<f64>]),
    closed: bool,
    zone: f64,
) -> Result<(), MakeError> {
    let joints: Vec<Piece> = path.joints().map(|(p, _, _)| *p).collect();
    let capped = super::walls::capped(path, closed, zone, lever(profile));
    let line = |i: Option<usize>| {
        i.and_then(|i| joints.get(i))
            .is_some_and(|p| matches!(p, Piece::Line { .. }))
    };
    let all = axes(profile, plane, path, zone, &capped)?;
    for (i, (b, at)) in all.iter().zip(reached).enumerate() {
        let (Some(b), None, Some(Piece::Arc { angle, .. })) = (b, at, joints.get(i)) else {
            continue;
        };
        if mitres.get(i).copied().flatten().is_some() {
            continue;
        }
        let [before, after] = mitred::legs(i, joints.len(), closed);
        let (past, pad) = (b.reach - b.radius, gamma(16) * b.scale);
        if past > pad
            && line(before)
            && line(after)
            && mitred::slants_past(
                profile.outer().segments(),
                b.toward,
                (b.radius, pad),
                angle.abs(),
                zone,
            )
        {
            return Err(MakeError::Unsupported(Unsupported::WallsBesideAxis {
                piece: i,
                reach: past,
                apart: beside(past, *angle),
            }));
        }
    }
    Ok(())
}

/// How far apart the straight walls either side of a bend of `angle` stand at its ends, `past`
/// past its axis.
fn beside(past: f64, angle: f64) -> f64 {
    let half = fmath::sin(0.5 * angle.abs());
    2.0 * past * half * half
}

/// [`Unsupported::WallsBesideAxis`] at the first bend of `bends` between two lines whose
/// stretches' walls past its axis are within the zone of each other (row `PF5372`).
///
/// The stretches' walls through the profile's farthest reach `e` past the axis both touch the
/// circle of radius `e` about it, at the bend's two ends, and cross `e tan(turn / 2)` from each
/// place. From there each runs on past the other by that length, and at its end stands
/// `e (1 - cos turn)` off it. Under the zone the two walls are one place to the union, which
/// then loses their crossing: it left edges the resolution cannot hold in a body the full check
/// passes, or failed. Read before anything is built, over the whole range, so what is left out
/// does not depend on how the union happens to fail. (A turn of a quarter or more parts the
/// walls by the reach at least, over the zone here: [`super::walls::band`].)
///
/// Where the legs are mitred past the axis ([`mitred::mitres`], row `PF5371`) their walls are
/// never beside each other, and the bend is not reached.
fn refuse_walls_beside(
    bends: &[Option<Bend>],
    joints: &[(Piece, f64)],
    closed: bool,
    zone: f64,
) -> Result<(), MakeError> {
    let n = joints.len();
    let line = |i: Option<usize>| {
        i.and_then(|i| joints.get(i))
            .is_some_and(|(p, _)| matches!(p, Piece::Line { .. }))
    };
    for (i, bend) in bends.iter().enumerate() {
        let (Some(b), Some((Piece::Arc { angle, .. }, _))) = (bend, joints.get(i)) else {
            continue;
        };
        let past = b.reach - b.radius;
        let [before, after] = mitred::legs(i, n, closed);
        if !(line(before) && line(after)) || angle.abs() >= FRAC_PI_2 {
            continue;
        }
        let apart = beside(past, *angle);
        if apart <= zone {
            return Err(MakeError::Unsupported(Unsupported::WallsBesideAxis {
                piece: b.piece,
                reach: past,
                apart,
            }));
        }
    }
    Ok(())
}

/// The plain sweep of `profile`, placed in `plane`, along `path`, a path [`takes`] takes.
///
/// # Errors
///
/// The stretches' plain sweep's, [`revolve`]'s for a side, [`Unsupported::BendCut`] where
/// the cut is not decided, [`Unsupported::CornerJoin`] where a union fails, [`Unsupported::CornerWallLost`]
/// where a wall has no face left, [`Unsupported::WallsBesideAxis`] where two stretches' walls
/// are one place to the resolution, or a [`Defect`].
pub(super) fn plain(
    profile: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    buried: bool,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    // A section whose plane faces back along the path (round a closed path the other way, or drawn
    // from behind) is the same points mirrored in the plane turned over, as the walls take it
    // (`walls::built`): [`carried`] lays the section's y axis by a turn from its x axis, which
    // holds only for one facing on. Laid so, one facing back was turned round its bends upside
    // down, its legs the right way up.
    if plane.z().as_vec().dot(station(path, 0.0)?.tangent.as_vec()) < 0.0 {
        let count: usize = core::iter::once(profile.outer())
            .chain(profile.holes())
            .map(|l| l.segments().len())
            .sum();
        let mut budget = cx.budget();
        let paid = crossing::charge(&mut Asks::new(&mut budget), count as u64, cx.stop);
        cx.scratch.note_charged(budget.used().min(budget.limit()));
        paid?;
        let mirror = super::placed::mirrored(profile, res, |at| {
            MakeError::Unsupported(Unsupported::Segment(at))
        })
        .map_err(|e| crate::pieces::error_of_held(e, profile))?;
        let back = super::placed::turned_over(plane)?;
        let stored = super::walls::Profile::Region(profile).stored_joins(joins);
        let mut made = plain(&mirror, &stored, &back, path, buried, cx)
            .map_err(|e| crate::pieces::error_as_held(e, &mirror, profile))?;
        crate::pieces::sweep_as_held(&mirror, profile, &mut made.faces);
        return Ok(made);
    }
    let closed = path.is_closed(res);
    let (bends, _) = bends_reached(profile, plane, path, zone, closed)?;
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let n = joints.len();
    let (x, z) = (plane.x().as_vec(), plane.z().as_vec());
    // each stretch, then the sides of the bends after it; the sides of bends before the first
    // stretch lead (SolidCraft's `swept_run`), each part ranked: 0 a stretch, 1 a bend's side
    // nearer the path, 2 its other side
    refuse_curves_round_bends_in_a_row(profile, &bends, &joints, zone)?;
    refuse_walls_beside(&bends, &joints, closed, zone)?;
    let mut groups: Vec<Vec<(u8, Part)>> = Vec::new();
    let mut lead: Vec<(u8, Part)> = Vec::new();
    let mut basis = None;
    let mut removed = Vec::new();
    let mut i = 0;
    while i < n {
        if let Some(Some(bend)) = bends.get(i) {
            // the reached bends after it about its axis turn with it as one: their sides
            // continue each other's surfaces, no union between them
            let through = run_through(&bends, &joints, i, (zone, lever(profile)));
            let parts = sides(
                profile,
                joins,
                plane,
                path,
                bend,
                through,
                &mut basis,
                &mut removed,
                cx,
            )?;
            match groups.last_mut() {
                Some(g) => g.extend(parts),
                None => lead.extend(parts),
            }
            i = through + 1;
            continue;
        }
        let j = i + bends.iter().skip(i).take_while(|b| b.is_none()).count();
        let pieces: Vec<Piece> = joints
            .get(i..j)
            .unwrap_or_default()
            .iter()
            .map(|(p, _)| *p)
            .collect();
        let sub = part(path, &pieces, |q| i + q, res)?;
        let f = joints.get(i).map_or(0.0, |(_, f)| *f);
        let st = station(path, f)?;
        let pose = if i == 0 {
            *plane
        } else {
            Frame::new(st.at, st.turn.apply(z), st.turn.apply(x))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?
        };
        let stretch = Within::new(path, &sub, i..j);
        let made =
            super::ends::plain(profile, joins, &pose, &sub, cx).map_err(|e| stretch.error(e))?;
        groups.push(vec![(
            0,
            Part {
                body: made.body,
                walls: made
                    .faces
                    .walls
                    .into_iter()
                    .enumerate()
                    .map(|(k, w)| (k + i, w))
                    .collect(),
                // round a closed path the stretches at its start meet face to face there:
                // their caps there are no faces of the sweep
                start: if i == 0 && !closed {
                    made.faces.start
                } else {
                    Vec::new()
                },
                end: if j == n && !closed {
                    made.faces.end
                } else {
                    Vec::new()
                },
                loose: Vec::new(),
                at_corners: Vec::new(),
                warnings: made
                    .faces
                    .warnings
                    .into_iter()
                    .map(|w| stretch.warning(w))
                    .collect(),
            },
        )]);
        i = j;
    }
    // the sides of bends the path starts with join the stretch they meet: round a closed
    // path the last (SolidCraft's `swept_run`), else the first; or they are the whole sweep
    match if closed {
        groups.last_mut()
    } else {
        groups.first_mut()
    } {
        Some(g) => g.append(&mut lead),
        None => groups.push(lead),
    }
    // in each group the stretch first, then each bend's sides in path order, the side nearer
    // the path first: each part joins what it meets face to face (a bend's two sides meet only
    // along its axis). A bend's far side joins before the next bend's near side, so where the
    // sweep's two caps lie in one plane (a half turn as two runs) the two near sides' caps,
    // which meet along the axis, are parted by the far sides first and never merge into one
    // face named as both caps (bend-review-1 V3d)
    // a side's or a stretch's wall a union leaves no face of lies inside what it meets where
    // `buried` (a closed path with no corner, [`takes`]): round it its stretches meet face to
    // face across every joint (PF3072), and a run swept by sides between cut corners
    // (module `cornered`) meets its own leads. Else, as on an open path, a wall lost is
    // [`Unsupported::CornerWallLost`] (sweep-review-4 (b))
    let bury = |_: usize, _: usize, _: usize| buried;
    let mut budget = cx.budget();
    let whole = in_one(groups, &bury, &mut Asks::new(&mut budget), cx);
    cx.scratch.note_charged(budget.used().min(budget.limit()));
    let whole = whole?;
    let mut walls: Vec<Option<Vec<Vec<Wall>>>> = vec![None; n];
    let lost = |piece| MakeError::Unsupported(Unsupported::CornerWallLost { piece });
    for (i, w) in whole.walls {
        if let Some(slot) = walls.get_mut(i) {
            *slot = Some(w);
        }
    }
    let by_sides = bends
        .iter()
        .enumerate()
        .filter(|(_, b)| b.is_some())
        .map(|(piece, _)| piece);
    for piece in by_sides {
        let sides: Vec<Vec<Vec<Option<Wall>>>> = whole
            .loose
            .iter()
            .filter(|(i, _)| *i == piece)
            .map(|(_, w)| w.clone())
            .collect();
        let w = merged(&sides).ok_or_else(|| lost(piece))?;
        if let Some(slot) = walls.get_mut(piece) {
            *slot = Some(w);
        }
    }
    let walls = walls
        .into_iter()
        .enumerate()
        .map(|(piece, w)| w.ok_or_else(|| lost(piece)))
        .collect::<Result<Vec<_>, MakeError>>()?;
    // what a lone bend's fin left out (`Fin`): recorded on the body, warned on a cap; after
    // what the sub-sweeps warned, carried through the unions (PF3539)
    let mut warnings = whole.warnings;
    let body = if removed.is_empty() {
        whole.body
    } else {
        let mut draft = whole.body.edit();
        for &r in &removed {
            draft.note_removed(r);
        }
        let (body, _) = draft
            .finish(cx.doc)
            .map_err(|e| MakeError::Defect(Defect::Finish(e.cause)))?;
        // one warning per record (PF3374), on the first cap (both caps' planes hold the axis
        // the fin stood on), else on the body's solid
        let on = whole
            .start
            .iter()
            .chain(&whole.end)
            .next()
            .map(|&f| scx_brep::Entity::Face(f))
            .or_else(|| super::cornered::solid_of(&body));
        warnings.extend(on.into_iter().flat_map(|entity| {
            removed.iter().map(move |r| Warning {
                entity,
                kind: WarningKind::FeatureRemoved { how: r.how },
            })
        }));
        body
    };
    Ok(Made {
        body,
        faces: SweepFaces {
            start: whole.start,
            end: whole.end,
            walls,
            corners: Vec::new(),
            basis,
            warnings,
        },
    })
}

/// The parts of each group united in turn, a stretch (rank 0) first, and then the groups, neighbours
/// first. `asks` pays for reading where their faces went.
fn in_one(
    groups: Vec<Vec<(u8, Part)>>,
    bury: &dyn Fn(usize, usize, usize) -> bool,
    asks: &mut Asks<'_>,
    cx: &mut Cx<'_>,
) -> Result<Part, MakeError> {
    let mut groups = groups
        .into_iter()
        .map(|mut group| {
            group.sort_by_key(|(rank, _)| *rank > 0);
            let mut acc: Option<Part> = None;
            for (_, p) in group {
                acc = Some(match acc {
                    Some(a) => unite(a, p, bury, asks, cx)?,
                    None => p,
                });
            }
            acc.ok_or(MakeError::Defect(Defect::Interval))
        })
        .collect::<Result<Vec<Part>, MakeError>>()?;
    while groups.len() > 1 {
        let mut next = Vec::with_capacity(groups.len().div_ceil(2));
        let mut it = groups.into_iter();
        while let Some(a) = it.next() {
            match it.next() {
                Some(b) => next.push(unite(a, b, bury, asks, cx)?),
                None => next.push(a),
            }
        }
        groups = next;
    }
    groups.pop().ok_or(MakeError::Defect(Defect::Interval))
}

#[cfg(test)]
mod tests {
    //! The runs carried onto the cut's sides ([`side_joins`], PF2617): a cubic split in three
    //! spans of one curve and closed by a line, cut by the line `x = 15` through its middle
    //! span.

    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_base::error::ErrorKind;
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The cut's pieces of `profile` on the side `x < 15` (`near`) or `x > 15`.
    fn cut(profile: &Region, near: bool) -> Vec<scx_planar::RegionPiece> {
        let res = Document::default().resolution();
        let (a, b) = if near { (-100.0, 15.0) } else { (15.0, 100.0) };
        let half = Region::new(
            vec![
                Segment::line(p(a, -100.0), p(b, -100.0)),
                Segment::line(p(b, -100.0), p(b, 100.0)),
                Segment::line(p(b, 100.0), p(a, 100.0)),
                Segment::line(p(a, 100.0), p(a, -100.0)),
            ],
            Vec::new(),
            res,
        )
        .unwrap();
        scx_planar::boolean_with_sources(
            &[profile],
            &[&half],
            RegionOp::Intersect,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    #[test]
    fn a_run_cut_by_the_axis_joins_its_parts_on_each_side() {
        // the cubic (0, 0), (8, 12), (22, 12), (30, 0) split at t = 1/3 and t = 2/3: the
        // middle span runs from x = 9.56 to x = 20.44, the cut at 15 inside it
        let at = |t: f64| {
            let u = 1.0 - t;
            p(
                3.0 * u * u * t * 8.0 + 3.0 * u * t * t * 22.0 + t * t * t * 30.0,
                3.0 * u * u * t * 12.0 + 3.0 * u * t * t * 12.0,
            )
        };
        let whole = [p(0.0, 0.0), p(8.0, 12.0), p(22.0, 12.0), p(30.0, 0.0)];
        // de Casteljau control points of the spans [0, 1/3], [1/3, 2/3], [2/3, 1]
        let span = |t0: f64, t1: f64| {
            let d = |t: f64| {
                let u = 1.0 - t;
                let c = whole;
                let dx = 3.0 * u * u * (c[1].x - c[0].x)
                    + 6.0 * u * t * (c[2].x - c[1].x)
                    + 3.0 * t * t * (c[3].x - c[2].x);
                let dy = 3.0 * u * u * (c[1].y - c[0].y)
                    + 6.0 * u * t * (c[2].y - c[1].y)
                    + 3.0 * t * t * (c[3].y - c[2].y);
                (dx, dy)
            };
            let h = (t1 - t0) / 3.0;
            let (a, b) = (at(t0), at(t1));
            let (da, db) = (d(t0), d(t1));
            Segment::cubic(
                a,
                p(a.x + h * da.0, a.y + h * da.1),
                p(b.x - h * db.0, b.y - h * db.1),
                b,
            )
        };
        let profile = Region::new(
            vec![
                span(0.0, 1.0 / 3.0),
                span(1.0 / 3.0, 2.0 / 3.0),
                span(2.0 / 3.0, 1.0),
                Segment::line(whole[3], whole[0]),
            ],
            Vec::new(),
            Document::default().resolution(),
        )
        .unwrap();
        let joins = vec![vec![false, true, true, false]];
        for near in [true, false] {
            let pieces = cut(&profile, near);
            assert_eq!(pieces.len(), 1);
            let piece = &pieces[0];
            let src = piece.sources.as_ref().unwrap();
            let got = side_joins(&profile, &joins, &piece.region, src);
            // each side: two cubic parts of the run (joined), the line's part, the cut line
            let segs = piece.region.outer().segments();
            assert_eq!(segs.len(), 4, "{segs:?}");
            let cubics: Vec<usize> = (0..4)
                .filter(|&j| matches!(segs[j], Segment::Cubic { .. }))
                .collect();
            assert_eq!(cubics.len(), 2, "{segs:?}");
            let n = segs.len();
            for j in 0..n {
                let after_cubic = cubics.contains(&j) && cubics.contains(&((j + n - 1) % n));
                assert_eq!(got[0][j], after_cubic, "near {near}: {got:?} {segs:?}");
            }
            // no joins asked: none
            assert!(side_joins(&profile, &[], &piece.region, src).is_empty());
            // the joint at the middle span's start not asked: the near side has no run
            let part = side_joins(
                &profile,
                &[vec![false, false, true, false]],
                &piece.region,
                src,
            );
            assert_eq!(part[0].contains(&true), !near, "{part:?}");
        }
    }

    /// sweep-review-5: a half disc of radius `r` with its flat side on the path (the mirror
    /// line, the section's `x = 0`) bulging to one side is not mirrored about the path,
    /// though its arc's centre and ends map onto its own; the full disc, two such halves, is.
    #[test]
    fn a_half_disc_on_the_path_is_not_mirrored_but_the_full_disc_is() {
        let res = Document::default().resolution();
        let zone = res.zone().mm();
        let q = |x: f64, z: f64| Point3::new(x, 0.0, z);
        let up = Vec3::new(0.0, -1.0, 0.0).normalized().unwrap();
        // the stadium: (0, -2) to (10, -2), half turns of radius 2 about (10, 0) and (0, 0)
        let pieces = [
            Piece::Line {
                from: q(0.0, -2.0),
                to: q(10.0, -2.0),
            },
            Piece::Arc {
                centre: q(10.0, 0.0),
                axis: up,
                start: q(10.0, -2.0),
                angle: PI,
            },
            Piece::Line {
                from: q(10.0, 2.0),
                to: q(0.0, 2.0),
            },
            Piece::Arc {
                centre: q(0.0, 0.0),
                axis: up,
                start: q(0.0, 2.0),
                angle: PI,
            },
        ];
        let path = Path::new(&pieces, res).unwrap();
        let t = Vec3::new(1.0, 0.0, 0.0);
        let plane = Frame::new(q(0.0, -2.0), t, Vec3::new(0.0, 1.0, 0.0).cross(t)).unwrap();
        let o = p(0.0, 0.0);
        for r in [1.5, 3.0] {
            let (a, b) = (p(0.0, -r), p(0.0, r));
            for (side, segments) in [
                (
                    "+x",
                    vec![
                        Segment::arc(o, a, b, scx_planar::Sense::Forward),
                        Segment::line(b, a),
                    ],
                ),
                (
                    "-x",
                    vec![
                        Segment::arc(o, b, a, scx_planar::Sense::Forward),
                        Segment::line(a, b),
                    ],
                ),
            ] {
                let half = Region::new(segments, Vec::new(), res).unwrap();
                assert!(
                    !mirror_symmetric(&half, &plane, &path, Ring::No, zone),
                    "r {r}, {side}"
                );
            }
            let full = Region::new(
                vec![
                    Segment::arc(o, a, b, scx_planar::Sense::Forward),
                    Segment::arc(o, b, a, scx_planar::Sense::Forward),
                ],
                Vec::new(),
                res,
            )
            .unwrap();
            assert!(
                mirror_symmetric(&full, &plane, &path, Ring::No, zone),
                "full r {r}"
            );
        }
    }

    /// `profile` seen from a bend about the section's own `y` axis.
    fn seen_from(profile: &Region) -> Drawn<'_> {
        let [x, y] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        Drawn {
            profile,
            axes: None,
            axis: y,
            from: [Point3::ORIGIN; 2],
            placed: [x, y],
            across: x,
            up: y,
            given: true,
            size: 1.0,
            turns: 1.0,
        }
    }

    /// What a straight-sided piece with a corner the cut made at `at` records, its three sides
    /// read as the drawn sides `from`, whose own ends are not by `at`.
    fn straight_end(drawn: &Drawn<'_>, at: Point2, from: [usize; 3], zone: f64) -> f64 {
        let piece = [at, p(4.0, -1.0), p(4.0, 1.0)];
        let sides = (0..3).map(|i| Segment::line(piece[i], piece[(i + 1) % 3]));
        let res = Document::default().resolution();
        let piece = Region::new(sides.collect(), Vec::new(), res).unwrap();
        let source = |segment| {
            vec![scx_planar::SegmentSource {
                operand: Which::A,
                region: 0,
                in_loop: LoopId::Outer,
                segment,
                whole: false,
            }]
        };
        let src = scx_planar::Sources {
            outer: from.map(source).to_vec(),
            holes: Vec::new(),
        };
        let out = drawn.left_out(&piece, &src, 1.0, zone);
        out.iter().map(|r| r.bound).sum()
    }

    /// `PF7684`: a point of the cut's a hair beside the crossing of a side so long that no two
    /// parameters of it near the crossing are as close as that is not taken for the crossing.
    #[test]
    fn a_point_a_hair_beside_a_long_sides_crossing_is_not_at_it() {
        let res = Document::default().resolution();
        let zone = res.zone().mm();
        // the diagonal crosses at the origin, a third of the way along: the parameters on either
        // side of 1/3 stand 2^-34 below it and 2^-33 above
        let l = f64::from(1 << 20);
        let corners = [p(-l, -l), p(2.0 * l, 2.0 * l), p(-l, 2.0 * l)];
        let line = Segment::line(corners[0], corners[1]);
        let curve = Segment::cubic(corners[0], p(0.0, 0.0), p(l, l), corners[1]);
        let hair = 1.0 / (32_768.0 * l);
        for side in [line, curve] {
            let rest = [1, 2].map(|i| Segment::line(corners[i], corners[(i + 1) % 3]));
            let sides = core::iter::once(side).chain(rest).collect();
            let region = Region::new(sides, Vec::new(), res).unwrap();
            let drawn = seen_from(&region);
            for q in [p(0.0, hair), p(0.0, -hair)] {
                assert!(drawn.seen(zone).off(q) >= hair, "{side:?} {q:?}");
                assert!(straight_end(&drawn, q, [0; 3], zone) > 0.0);
            }
            // the line's crossing is read exactly; the curve's is not known to the rounding
            let at = drawn.seen(zone).off(p(0.0, 0.0));
            let straight = straight_end(&drawn, p(0.0, 0.0), [0; 3], zone);
            if matches!(side, Segment::Line { .. }) {
                assert_eq!((at, straight), (0.0, 0.0));
            } else {
                assert!(at < 1e-8, "{at}");
            }
        }
    }

    /// `PF7684`: where the middle of the bracket is not told from the zero, a quarter goes by the side
    /// its inner end is proved on, not by its being off the zero: the reviewer's control, the zero at
    /// 1/5 with both quarters' ends past it, and its mirror images.
    #[test]
    fn a_bracket_with_both_quarters_on_one_side_keeps_its_zero() {
        for (zero, loose) in [(0.2, Ivl::new(-0.01, 0.61)), (0.8, Ivl::new(-0.61, 0.01))] {
            for rising in [true, false] {
                let turned = |v: Ivl| if rising { v } else { Ivl::new(-v.hi, -v.lo) };
                let off = |t: f64| {
                    let at = t - zero;
                    turned(if t == 0.5 {
                        loose
                    } else {
                        Ivl::new(at - 1e-15, at + 1e-15)
                    })
                };
                // both quarters' ends on one side
                assert_eq!(off(0.25).lo > 0.0, off(0.75).lo > 0.0);
                let (a, b) = bracketed((0.0, 1.0), rising, off, |_, _| turned(Ivl::from(1.0)));
                assert!(a <= zero && zero <= b, "{zero} {rising}: {a} {b}");
                assert!(b - a < 1e-14, "{zero} {rising}: {a} {b}");
            }
        }
        // nothing told anywhere inside: all of it stays
        let blind = |_: f64| Ivl::new(-1.0, 1.0);
        let kept = bracketed((0.0, 1.0), true, blind, |_, _| Ivl::from(1.0));
        assert_eq!(kept, (0.0, 1.0));
    }

    /// `PF7684`: a point the cut has on the axis moved nothing only where the profile crosses the
    /// axis there. A drawn end near it is as far off as it was drawn, one just past the resolution
    /// too, and so is a side that comes near and turns back.
    #[test]
    fn a_point_on_the_axis_moved_nothing_only_where_the_profile_crosses_it() {
        let res = Document::default().resolution();
        let zone = res.zone().mm();
        let region = |v: &[Point2]| {
            let n = v.len();
            let lines = (0..n).map(|i| Segment::line(v[i], v[(i + 1) % n]));
            Region::new(lines.collect(), Vec::new(), res).unwrap()
        };
        // two sides across the axis, at 0 and at 3
        let slab = region(&[p(-1.0, 0.0), p(4.0, 0.0), p(4.0, 3.0), p(-1.0, 3.0)]);
        let drawn = seen_from(&slab);
        assert_eq!(drawn.seen(zone).off(p(0.0, 0.0)), 0.0);
        assert_eq!(drawn.seen(zone).off(p(0.0, 3.0)), 0.0);
        // one the cut left beside the axis moves by that
        assert!(drawn.seen(zone).off(p(4e-6, 3.0)) >= 4e-6);
        // a tip short of the axis, as near as the cut can leave it, on the axis or not
        for e in [3e-6, 0.95 * zone, 1.05 * zone] {
            let tip = region(&[p(e, 0.0), p(4.0, -3.0), p(4.0, 3.0)]);
            let drawn = seen_from(&tip);
            for q in [0.0, 1e-6, e.min(zone)] {
                assert!(drawn.seen(zone).off(p(q, 0.0)) >= e, "{e} {q}");
            }
        }
        // a parabola's turn 4e-6 short of the axis, no drawn point near
        let turn = Segment::parabola(p(1.0, -2.0), p(8e-6 - 1.0, 0.0), p(1.0, 2.0));
        let bowl = Region::new(
            vec![turn, Segment::line(p(1.0, 2.0), p(1.0, -2.0))],
            Vec::new(),
            res,
        );
        let bowl = bowl.unwrap();
        assert!(seen_from(&bowl).seen(zone).off(p(0.0, 0.0)) >= 4e-6);
    }

    /// `PF7684`: a crossing of the axis within a few resolutions of a point of the cut's is not a
    /// crossing at it. The cubic `x = 1/4 + (u^2 - u^3) / 32`, `y = u` (in resolutions) stands a
    /// quarter of one off the axis at the origin and crosses it only between heights 2 and 3.
    #[test]
    fn a_crossing_beside_a_point_of_the_cut_is_not_one_at_it() {
        let res = Document::default().resolution();
        let zone = res.zone().mm();
        let z = |x: f64, y: f64| p(x * zone, y * zone);
        let cubic = Segment::cubic(
            z(8.125, -6.0),
            z(-6.875, -2.0),
            z(6.625, 2.0),
            z(-5.375, 6.0),
        );
        let (low, high) = (p(4.0, -3.0), p(4.0, 3.0));
        let sides = vec![
            cubic,
            Segment::line(cubic.end(), high),
            Segment::line(high, low),
            Segment::line(low, cubic.start()),
        ];
        let region = Region::new(sides, Vec::new(), res).unwrap();
        let drawn = seen_from(&region);
        // the curved walls' reading, and the straight ones' at the end of a side
        assert!(drawn.seen(zone).off(p(0.0, 0.0)) >= 0.25 * zone);
        let straight = |at: Point2| straight_end(&drawn, at, [3, 2, 1], zone);
        assert!(straight(p(0.0, 0.0)) > 0.0);

        // where it does cross: 8 + u^2 - u^3 = 0
        let mut u = 2.4_f64;
        for _ in 0..20 {
            u -= (8.0 + u * u - u * u * u) / (2.0 * u - 3.0 * u * u);
        }
        assert_eq!(drawn.seen(zone).off(z(0.0, u)), 0.0);
        assert_eq!(straight(z(0.0, u)), 0.0);
        // and by a thousandth of the resolution beside that it is another point
        assert!(drawn.seen(zone).off(z(0.0, u + 1e-3)) > 1e-4 * zone);
    }

    /// `PF7684`: curves that cross the axis cleanly are proved to, at any slope and in a section
    /// turned about the axis's normal; two crossings within the resolution prove nothing.
    #[test]
    fn a_curves_own_crossing_is_proved_at_its_place() {
        let res = Document::default().resolution();
        let zone = res.zone().mm();
        // y^2 = x + 1, from (3, -2) by (-1, 0) to (3, 2): it crosses at heights -1 and 1
        let bowl = |low: f64| {
            let turn = Segment::parabola(p(3.0, -2.0), p(2.0 * low - 3.0, 0.0), p(3.0, 2.0));
            Region::new(
                vec![turn, Segment::line(p(3.0, 2.0), p(3.0, -2.0))],
                Vec::new(),
                res,
            )
            .unwrap()
        };
        let region = bowl(-1.0);
        for y in [-1.0, 1.0] {
            assert_eq!(seen_from(&region).seen(zone).off(p(0.0, y)), 0.0, "{y}");
        }
        // a circle of radius 5 about (3, 0): at heights -4 and 4
        let circle = Segment::circle(p(3.0, 0.0), 5.0, scx_planar::Sense::Forward);
        let disc = Region::new(vec![circle], Vec::new(), res).unwrap();
        for y in [-4.0, 4.0] {
            assert_eq!(seen_from(&disc).seen(zone).off(p(0.0, y)), 0.0, "{y}");
        }
        // the section's axes turned by the angle of (3, 4, 5): the axis at 3x + 4y = 0
        let turned = Drawn {
            placed: [Vec3::new(0.6, 0.8, 0.0), Vec3::new(-0.8, 0.6, 0.0)],
            ..seen_from(&disc)
        };
        // the centre stands at (1.8, 2.4): 4.6647 above and below it
        let half = (25.0_f64 - 1.8 * 1.8).sqrt();
        for y in [2.4 - half, 2.4 + half] {
            assert_eq!(turned.seen(zone).off(p(0.0, y)), 0.0, "{y}");
        }
        // half an ellipse of semi-axes 5 and 2.5 about (2, 0), its major axis along (3, 4), over that
        // axis: by its equation it crosses at height 3/2, and its other half at -111/26
        let (centre, major) = (p(2.0, 0.0), scx_num::vector2d::Vec2::new(3.0, 4.0));
        let ends = [p(5.0, 4.0), p(-1.0, -4.0)];
        let half = Segment::ellipse(centre, major, 0.5, ends, scx_planar::Sense::Forward);
        let corner = p(5.0, -4.0);
        let rest = [
            Segment::line(ends[1], corner),
            Segment::line(corner, ends[0]),
        ];
        let over = core::iter::once(half).chain(rest).collect();
        let over = Region::new(over, Vec::new(), res).unwrap();
        assert_eq!(seen_from(&over).seen(zone).off(p(0.0, 1.5)), 0.0);
        assert!(seen_from(&over).seen(zone).off(p(0.0, 1.5 + 1e-3 * zone)) > 1e-4 * zone);
        // past the axis by a hair: it crosses twice within the resolution of the point between
        let hair = bowl(-1e-12);
        assert!(seen_from(&hair).seen(zone).off(p(0.0, 0.0)) >= 1e-12);
    }

    /// `PF7684`: the circle a cut's arc is on was drawn touching the axis where every drawn arc it
    /// can be is proved to, by both its ends' radii and not by their mean.
    #[test]
    fn a_circle_was_drawn_touching_only_where_both_ends_radii_say_so() {
        let res = Document::default().resolution();
        let zone = res.zone().mm();
        let half = |low: f64, high: f64| {
            let (a, b) = (p(10.0, -low), p(10.0, high));
            let arc = Segment::arc(p(10.0, 0.0), a, b, scx_planar::Sense::Forward);
            Region::new(vec![arc, Segment::line(b, a)], Vec::new(), res).unwrap()
        };
        let asked = |low: f64, high: f64| {
            let region = half(low, high);
            let drawn = seen_from(&region);
            drawn.seen(zone).touches(p(10.0, 0.0), 0.5 * (low + high))
        };
        assert!(asked(10.0, 10.0));
        assert!(!asked(9.999_999, 10.000_005));
        assert!(!asked(10.0, 10.000_004));
        assert!(!asked(10.0, 10.0_f64.next_up()));
        // no arc of that circle: nothing says it touches
        let region = half(10.0, 10.0);
        assert!(!seen_from(&region).seen(zone).touches(p(5.0, 0.0), 5.0));
        // axes that a turn before the bend rounded prove nothing
        let drawn = Drawn {
            given: false,
            ..seen_from(&region)
        };
        assert!(!drawn.seen(zone).touches(p(10.0, 0.0), 10.0));
    }

    /// A budget that runs out while the profile is cut along the bend's axis is a spent budget, and
    /// a stop there a stop.
    #[test]
    fn a_stop_and_a_spent_budget_in_the_cut_along_the_axis_are_told_as_themselves() {
        let doc = Document::default();
        let res = doc.resolution();
        let corners = [p(-5.0, 0.0), p(5.0, 0.0), p(5.0, 2.0), p(-5.0, 2.0)];
        let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
        let bar = Region::new(sides.collect(), Vec::new(), res).unwrap();
        let start = Point3::new(10.0, 0.0, 0.0);
        let quarter = Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start,
            angle: FRAC_PI_2,
        };
        let path = Path::new(&[quarter], res).unwrap();
        let plane = Frame::new(start, Vec3::Y, Vec3::X).unwrap();
        let bends = axes(&bar, &plane, &path, res.zone().mm(), &[]).unwrap();
        let bend = bends[0].as_ref().unwrap();
        let cut = |limit: u64, stop: &Stop| {
            let mut plain = scx_brep::op::PlainCx::with_budget(limit);
            let made = pieces_at_axis(&bar, true, bend, &bar, &plain.cx_stopping(&doc, stop));
            made.map(|pieces| pieces.len())
        };
        let stop = Stop::new();
        assert_eq!(cut(u64::MAX, &stop), Ok(1));
        let spent = cut(0, &stop).unwrap_err();
        assert_eq!(spent.kind(), ErrorKind::Exhausted, "{spent:?}");
        stop.set();
        assert_eq!(cut(u64::MAX, &stop), Err(MakeError::Stopped(Stopped)));
    }
}
