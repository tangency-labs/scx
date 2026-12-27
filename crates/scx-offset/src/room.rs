// Written for solidcorex. Apache-2.0.
//! The room test before an inward wall (the pin's `offset::wall_room`, SolidCraft's
//! `leaves_cavity`; row `PF4474`): whether an inward offset of `wall` from the faces of a
//! solid leaves a cavity, shown by a witness.
//!
//! A point counts only as the centre of a ball inside the solid, reached through material:
//! the balls start at face samples and step inward along the normal, then climb from ball to
//! ball away from the nearest offset face. A step of `h` from a sample ends at a ball's centre
//! when no face is nearer to it than `h`. The search runs on the closest-point solves
//! ([`scx_bodyq::closest_to_point`]); a witness it finds is certified on lower bounds of its
//! distances ([`scx_surface::Surface::distance_floor`]): [`WallRoom::Room`] names a point that is there,
//! [`WallRoom::NotShown`] claims nothing. The search is sampled, as the pin's: it is not a
//! proof that there is no room (a climb can stall on a ridge between two faces).
//!
//! Ported as the pin writes it (its grid, step and halving counts and its margin of ten
//! resolutions are the pin's constants, named below); the pin's tolerance (`tol`) is the
//! body's zone. Not ported: the pin's `Unmeasurable` (every scx surface kind has a distance
//! floor; a floor that proves nothing only fails the certificate).
//!
//! **One planar face moved in** ([`face_offset_room`], the pin's `face_offset_room_of_proved`,
//! row `PF4533`): a plane face whose uv grid lands nothing inside its trim is sampled by the
//! middles of the face's interior line runs (the pin's `sample_planar_trim`), and a climb whose
//! first ball does not fit halves it down to the margin beyond the wall (the pin's planar seed
//! halving), so a face moved along a wall thinner than the first ball still finds its room.
//! Its climb gains depth along the face's inward normal rather than distance from the face,
//! steering round the nearest boundary where a straight step would meet it first (the pin's
//! `planar_climb_direction`, row `PF4583`: a cut across a thin ring, whose inward normal
//! leads out through the bore), and its witness must lie deeper than the claim behind the
//! face's plane on a certified bound ([`scx_surface::Plane::depth_floor`]) before the
//! clearance certificate.

use scx_bodyq::{BodyqError, closest_to_point};
use scx_brep::{Brep, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::OffsetError;

/// Face samples per side of a face's uv box (the pin's `GRID`).
const GRID: usize = 5;

/// The finest grid a face with no sample inside its trims is sampled on (sides double from
/// [`GRID`]; the pin's `FINEST`).
const FINEST: usize = 40;

/// The most face samples taken (the pin's `MAX_SAMPLES`).
const MAX_SAMPLES: usize = 2048;

/// The most climbing steps from one sample that take the point deeper (the pin's `STEPS`).
const STEPS: usize = 48;

/// The most times one climb halves its stride (the pin's `HALVINGS`); a climb also ends once
/// its stride is under a tenth of the zone.
const HALVINGS: usize = 64;

/// The thinnest cavity a shell keeps, in zones (the pin's `RESOLUTION`, solidcraft#27213):
/// a witness is certified more than half of it beyond the wall.
const RESOLUTION: f64 = 10.0;

/// What [`wall_room`] shows.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum WallRoom {
    /// Room, with its witness: `centre` is more than `clearance` (a certified lower bound,
    /// above the wall and half the thinnest cavity kept) from every offset face, reached from
    /// a face sample by balls proved free of the boundary but for the first `gap` at the
    /// sample.
    Room {
        /// The witness.
        centre: Point3,
        /// Its certified distance from the offset faces.
        clearance: f64,
        /// The length of its path from the sample not proved free of the boundary.
        gap: f64,
    },
    /// No witness was found or proved: no claim either way.
    NotShown {
        /// How far in from every offset face a witness had to be shown to be: the wall and
        /// half the thinnest cavity kept.
        needs: f64,
        /// The farthest from the offset faces any point the search reached inside the body
        /// was, by the closest-point solves (not certified), or for one planar face its depth
        /// along the face's inward normal; `None` where it reached none. Sampled progress,
        /// never a safe move.
        deepest: Option<f64>,
        /// A point at least `needs` in was reached but its certificate fell short: not a body
        /// shown too thin.
        unproved: bool,
    },
    /// Every face is open: nothing is offset.
    NoWalls,
}

/// The faces searched, each with its box.
struct FaceSet {
    faces: Vec<FaceId>,
    boxes: Vec<Extent3d>,
}

/// A refusal of the closest-point solve: work that stops the test, or a face skipped (the
/// pin skips a face whose solve ends in an operation failure).
fn solved<T>(r: Result<T, BodyqError>) -> Result<Option<T>, OffsetError> {
    match r {
        Ok(t) => Ok(Some(t)),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(_) => Ok(None),
    }
}

impl FaceSet {
    /// The faces of `body` that `keep` keeps; `None` where a face's box cannot be made (the
    /// pin's search then shows nothing).
    fn of(body: &Brep, keep: impl Fn(FaceId) -> bool) -> Option<Self> {
        let mut set = Self {
            faces: Vec::new(),
            boxes: Vec::new(),
        };
        for f in body.faces().filter(|f| keep(f.id())) {
            set.boxes.push(f.bounding_box()?);
            set.faces.push(f.id());
        }
        Some(set)
    }

    /// The distance from `p` to the nearest face, with the nearest point; infinite where none
    /// answers. A face whose box is farther than the nearest face so far is skipped.
    fn nearest(
        &self,
        body: &Brep,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Option<Point3>), OffsetError> {
        let (mut best, mut at) = (f64::INFINITY, None);
        for (&f, bx) in self.faces.iter().zip(&self.boxes) {
            if bx.min_distance_to_point(p) >= best {
                continue;
            }
            let Some(Some(c)) = solved(closest_to_point(body, &[f], &[], p, budget, stop))? else {
                continue;
            };
            let d = c.distance.mm();
            if d.is_finite() && d < best {
                best = d;
                at = Some(c.point);
            }
        }
        Ok((best, at))
    }

    /// Whether `nearest(p)` is finite and at least `h`, solving only the faces whose boxes
    /// are nearer than `h`, the face at index `first` (the one the ball was stepped in from)
    /// first, then nearest box first, ending at the first one under `h`; where none of them
    /// answers, `nearest` in full. The same verdict as `nearest`'s (the pin's `clear_of`).
    fn clear_of(
        &self,
        body: &Brep,
        p: Point3,
        h: f64,
        first: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let mut near: Vec<(f64, usize)> = self
            .boxes
            .iter()
            .enumerate()
            .map(|(i, bx)| (bx.min_distance_to_point(p), i))
            .filter(|&(d, _)| d < h)
            .collect();
        near.sort_by(|a, b| {
            (a.1 != first)
                .cmp(&(b.1 != first))
                .then(a.0.total_cmp(&b.0))
                .then(a.1.cmp(&b.1))
        });
        let mut answered = false;
        for (_, i) in near {
            let Some(&f) = self.faces.get(i) else {
                continue;
            };
            let Some(Some(c)) = solved(closest_to_point(body, &[f], &[], p, budget, stop))? else {
                continue;
            };
            let d = c.distance.mm();
            if d.is_finite() {
                if d < h {
                    return Ok(false);
                }
                answered = true;
            }
        }
        if answered {
            return Ok(true);
        }
        let (r, _) = self.nearest(body, p, budget, stop)?;
        Ok(r.is_finite() && r >= h)
    }
}

/// What the search asks of a witness beyond the wall (the pin's `Margin`): a cavity at least
/// some width across, whatever the part's size or the wall.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Margin {
    /// The direct step's length inward from a sample.
    step: f64,
    /// How far from the offset faces a point the search reaches must be to be certified.
    found: f64,
    /// What the certificate claims: a clearance above this.
    claim: f64,
}

impl Margin {
    /// A cavity [`RESOLUTION`] zones across (the pin's `Margin::resolution`).
    fn resolution(wall: f64, zone: f64) -> Self {
        Self::cavity_width(wall, RESOLUTION * zone)
    }

    /// A cavity `width` across (the pin's `Margin::cavity_width`): a witness past half the
    /// width leaves room for a ball that wide; the direct step goes the full width past the
    /// wall so it can clear the claim despite rounding.
    fn cavity_width(wall: f64, width: f64) -> Self {
        let half = 0.5 * width;
        Self {
            step: wall + width,
            found: wall + half,
            claim: wall + half,
        }
    }
}

/// The side of face `f` its material lies on, as a sign on the natural normal: `Some(1)`
/// where the front's region is solid and the back's is not, `Some(-1)` the other way,
/// `None` where the face does not part material from void.
fn inward_sign(body: &Brep, f: FaceId) -> Option<f64> {
    let face = body.face(f)?;
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some(1.0),
        (false, true) => Some(-1.0),
        _ => None,
    }
}

/// Whether an inward offset of `wall` (> 0) from every face of the solid `body` but `open`
/// leaves a cavity at least [`RESOLUTION`] zones across (the pin's `shell_wall_room`, its
/// search and certificate as written: module docs). `None` for a wall not finite and
/// positive, a body with no solid, or a face that does not part material from void (the
/// pin's `InvalidInput`).
///
/// # Errors
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
pub(crate) fn wall_room(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<WallRoom>, OffsetError> {
    search(
        body,
        open,
        wall,
        Walls::Shell,
        Margin::resolution,
        budget,
        stop,
    )
}

/// [`wall_room`] as an inward shell asks it (the pin's `shell_wall_room_of_proved`, which
/// `shell_with` runs before it builds): with no face open a cavity one zone across is enough
/// (the pin's `Margin::cavity_width` of the body's tolerance, the resolution at which the
/// kernel separates vertices), with any face open [`RESOLUTION`] zones, as [`wall_room`].
///
/// # Errors
/// As [`wall_room`].
pub(crate) fn shell_room(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<WallRoom>, OffsetError> {
    let margin = if open.is_empty() {
        Margin::cavity_width
    } else {
        Margin::resolution
    };
    search(body, open, wall, Walls::Shell, margin, budget, stop)
}

/// [`wall_room`] for an inward move of the faces `picked` of `body` by `wall`, every other
/// face open (the pin's `face_offset_room_of_proved`): where `picked` is one planar face, its
/// trim is also sampled by its interior lines and the climb's first ball is halved to fit
/// (module docs).
///
/// # Errors
/// As [`wall_room`].
pub(crate) fn face_offset_room(
    body: &Brep,
    picked: &[FaceId],
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<WallRoom>, OffsetError> {
    let open: Vec<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !picked.contains(f))
        .collect();
    let walls = match picked {
        [f] if body
            .face(*f)
            .is_some_and(|face| matches!(face.surface(), Surface::Plane(_))) =>
        {
            Walls::PlanarFace
        }
        _ => Walls::Shell,
    };
    search(body, &open, wall, walls, Margin::resolution, budget, stop)
}

/// What the offset faces of a room search are (the pin's `planar_face_offset` flag).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Walls {
    /// Any set of faces, as a shell's.
    Shell,
    /// One planar face moved in.
    PlanarFace,
}

/// The search of [`wall_room`] and [`face_offset_room`].
#[allow(clippy::too_many_lines)]
fn search(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    kind: Walls,
    margin: fn(f64, f64) -> Margin,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<WallRoom>, OffsetError> {
    if !(wall.is_finite() && wall > 0.0) {
        return Ok(None);
    }
    let mut inward = Vec::new();
    for f in body.faces() {
        let Some(s) = inward_sign(body, f.id()) else {
            return Ok(None);
        };
        inward.push((f.id(), s));
    }
    if inward.is_empty() {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let m = margin(wall, zone);
    let min_seed = m.step - wall;
    let initial_seed = min_seed.max(1e3 * zone);
    if !m.step.is_finite() || !initial_seed.is_finite() {
        return Ok(None);
    }
    let not_shown = |deepest: Option<f64>, unproved: bool| WallRoom::NotShown {
        needs: m.found,
        deepest,
        unproved,
    };
    let (Some(all), Some(walls)) = (
        FaceSet::of(body, |_| true),
        FaceSet::of(body, |f| !open.contains(&f)),
    ) else {
        return Ok(Some(not_shown(None, false)));
    };
    if walls.faces.is_empty() {
        return Ok(Some(WallRoom::NoWalls));
    }
    // Each sample with its face's index in `all`.
    let mut samples: Vec<(Point3, Vec3, usize)> = Vec::new();
    for &(f, sign) in inward.iter().filter(|(f, _)| !open.contains(f)) {
        let own = all.faces.iter().position(|&g| g == f).unwrap_or(usize::MAX);
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let first = samples.len();
        sample_wall(body, f, sign, own, &mut samples);
        if kind == Walls::PlanarFace && samples.len() == first {
            sample_planar_trim(body, f, sign, own, &mut samples);
        }
    }
    // One planar face moved in: its plane and whether its material lies against the plane's
    // normal (the pin's `planar_face_offset`, the face whose inward depth is certified).
    let plane = match (kind, walls.faces.as_slice()) {
        (Walls::PlanarFace, &[f]) => {
            let Some(Surface::Plane(p)) = body.face(f).map(|face| face.surface().clone()) else {
                return Ok(Some(not_shown(None, false)));
            };
            let Some(&(_, sign)) = inward.iter().find(|(g, _)| *g == f) else {
                return Ok(Some(not_shown(None, false)));
            };
            Some((p, sign < 0.0))
        }
        _ => None,
    };
    // A step of `h` inward from a sample ends at a ball's centre when no face is nearer to it
    // than `h`: the centre, its distance from the nearest face and the nearest point.
    let ball = |s: Point3, n: Vec3, h: f64, budget: &mut Budget| {
        let c = s + n * h;
        let (r, nearest) = all.nearest(body, c, budget, stop)?;
        Ok::<_, OffsetError>(
            nearest
                .filter(|_| r.is_finite() && r >= h * (1.0 - 1e-9))
                .map(|at| (c, r, at)),
        )
    };
    // A witness certified (the pin's `certify`): a planar face's witness must first lie
    // deeper than the claim behind the face's plane, on a certified bound.
    let certify = |s: Point3, chain: &[Point3]| {
        if let Some((p, against)) = &plane {
            let depth = chain.last().and_then(|&c| p.depth_floor(c, *against));
            if depth.is_none_or(|d| d <= m.claim) {
                return None;
            }
        }
        certified(body, &all.faces, &walls.faces, s, chain, m)
    };
    let mut unproved = false;
    let mut deepest: Option<f64> = None;
    let mut reached = |d: f64| {
        if d.is_finite() {
            deepest = Some(deepest.map_or(d, |x: f64| x.max(d)));
        }
    };
    // First the direct step from each sample.
    let h = m.step * (1.0 - 1e-9);
    for &(s, n, own) in &samples {
        let c = s + n * m.step;
        // A sample nearer than `h` to `c` shows the ball is not clear without a solve.
        let under = |q: &(Point3, Vec3, usize)| (q.0 - c).length() < h * (1.0 - 1e-12);
        if samples.iter().filter(|q| q.2 == own).any(under) || samples.iter().any(under) {
            continue;
        }
        if !all.clear_of(body, c, h, own, budget, stop)? {
            continue;
        }
        let d = walls.nearest(body, c, budget, stop)?.0;
        reached(d);
        if d >= m.found {
            let room = certify(s, &[c]);
            unproved |= room.is_none();
            if room.is_some() {
                return Ok(room);
            }
        }
    }
    // Then climbing, from a small ball at each sample, by most of the ball's radius while the
    // depth grows: the distance from the offset faces, or for one planar face the depth along
    // its inward normal, which can grow while the climb goes round a boundary (the pin's
    // `planar_climb_direction`). A step that does not make it grow is tried again at half the
    // length. A step counts as deeper when it gains more than a billionth of the depth, but
    // never more than a hundredth of the zone.
    let creep = |d: f64| (1e-9 * d).min(0.01 * zone);
    for &(s, n, _) in &samples {
        let depth_at = |p: Point3, budget: &mut Budget| {
            if plane.is_some() {
                Ok(((p - s).dot(n), None))
            } else {
                walls.nearest(body, p, budget, stop)
            }
        };
        let mut seed = initial_seed;
        let mut start = ball(s, n, seed, budget)?;
        // A planar face moved in along a part narrower than the first ball: the ball is
        // halved down to the margin beyond the wall until it fits (the pin's planar seed).
        while plane.is_some() && start.is_none() && seed > min_seed && min_seed > 0.0 {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            seed = (0.5 * seed).max(min_seed);
            start = ball(s, n, seed, budget)?;
        }
        let Some((mut c, mut r, mut boundary)) = start else {
            continue;
        };
        let mut chain = vec![c];
        let (mut d, mut q) = depth_at(c, budget)?;
        let mut stride = 0.9;
        let (mut steps, mut halvings) = (0, 0);
        // the chain's length when it was last certified
        let mut tried = 0;
        while steps < STEPS {
            reached(d);
            if d >= m.found && tried == 0 {
                tried = chain.len();
                let room = certify(s, &chain);
                unproved |= room.is_none();
                if room.is_some() {
                    return Ok(room);
                }
            }
            // a step this short moves the point by less than the claim can tell
            if stride * r < 0.1 * zone {
                break;
            }
            stop.check().map_err(|_| OffsetError::Stopped)?;
            let next = if plane.is_some() {
                c + planar_climb_direction(n, c - boundary, (m.found - d).max(0.0)) * (stride * r)
            } else {
                let Some(at) = q.filter(|_| d > 0.0 && d.is_finite()) else {
                    break;
                };
                c + (c - at) * (stride * r / d)
            };
            let (rn, nearest) = all.nearest(body, next, budget, stop)?;
            let Some(nearest) = nearest.filter(|_| rn > 0.0 && rn.is_finite()) else {
                break;
            };
            let (dn, qn) = depth_at(next, budget)?;
            if dn <= d + creep(d) {
                halvings += 1;
                if halvings > HALVINGS {
                    break;
                }
                stride *= 0.5;
                continue;
            }
            steps += 1;
            (c, r, boundary, d, q) = (next, rn, nearest, dn, qn);
            chain.push(c);
        }
        reached(d);
        if d >= m.found && tried != chain.len() {
            let room = certify(s, &chain);
            unproved |= room.is_none();
            if room.is_some() {
                return Ok(room);
            }
        }
    }
    Ok(Some(not_shown(deepest, unproved)))
}

/// The direction of a planar climb's next step from a ball whose nearest boundary point lies
/// `away` behind its centre, with `remaining` depth still wanted along the unit `inward`
/// (the pin's `planar_climb_direction`): straight in where the plane through the boundary
/// point across `away` leaves room for the rest of the depth, else the bisector of `inward`
/// and the direction away from the boundary, along which both the depth and the clearance
/// grow. It only steers the search: each step and the witness are checked on the faces.
fn planar_climb_direction(inward: Vec3, away: Vec3, remaining: f64) -> Vec3 {
    let Some((clearance, gradient)) = away.length_and_unit() else {
        return inward;
    };
    let gradient = gradient.as_vec();
    if -inward.dot(gradient) * remaining <= clearance {
        return inward;
    }
    (inward + gradient)
        .length_and_unit()
        .map_or(inward, |(_, dir)| dir.as_vec())
}

/// Samples face `f` on a grid over its uv box, refining it while no point lands inside the
/// face (the pin's `sample_wall`): each point with its unit normal into the material.
fn sample_wall(
    body: &Brep,
    f: FaceId,
    sign: f64,
    own: usize,
    samples: &mut Vec<(Point3, Vec3, usize)>,
) {
    let Some(face) = body.face(f) else {
        return;
    };
    let Some(uv) = face.uv_box() else {
        return;
    };
    let surface = face.surface();
    let (lo, size) = (uv.min(), uv.size());
    let first = samples.len();
    let mut side = GRID;
    while samples.len() == first && side <= FINEST {
        for i in 0..side {
            for j in 0..side {
                if samples.len() >= MAX_SAMPLES {
                    return;
                }
                #[allow(clippy::cast_precision_loss)]
                let at = Point2::new(
                    lo.x + size.x * (i as f64 + 0.5) / side as f64,
                    lo.y + size.y * (j as f64 + 0.5) / side as f64,
                );
                if face.contains_uv(at) != Some(UvSide::Inside) {
                    continue;
                }
                let p = surface.point(at);
                let Some(n) = surface.normal(at, [Approach::Above, Approach::Above]) else {
                    continue;
                };
                if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
                    continue;
                }
                samples.push((p, n.as_vec() * sign, own));
            }
        }
        side *= 2;
    }
}

/// Samples the plane face `f` by the middles of its interior line runs (the pin's
/// `sample_planar_trim`, on [`scx_brep::record::FaceRecord::line_uvs`]): for a plane face the
/// grid of [`sample_wall`] landed nothing inside, as a cap trimmed to arms narrower than the
/// grid's spacing. Each point with the plane's unit normal into the material; no more than
/// [`MAX_SAMPLES`] in all.
fn sample_planar_trim(
    body: &Brep,
    f: FaceId,
    sign: f64,
    own: usize,
    samples: &mut Vec<(Point3, Vec3, usize)>,
) {
    let Some(face) = body.face(f) else {
        return;
    };
    let Surface::Plane(pl) = face.surface() else {
        return;
    };
    let inward = pl.frame().z().as_vec() * sign;
    let room = MAX_SAMPLES.saturating_sub(samples.len());
    samples.extend(
        face.record()
            .line_uvs()
            .into_iter()
            .map(|uv| face.surface().point(uv))
            .filter(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
            .take(room)
            .map(|p| (p, inward, own)),
    );
}

/// The part of a step of computed length `step` from the sample not proved free of the
/// boundary, the step's end proved `lower` from every face (the pin's `gap_of`): rounded up,
/// never below 0.
fn gap_of(step: f64, lower: f64) -> f64 {
    ((step * (1.0 + gamma(4)) - lower) * (1.0 + gamma(1))).max(0.0)
}

/// The certified lower bound of the distance from `p` to the nearest of `faces`, asked to
/// reach `want` (the pin's `least`, `face_least`): each face's surface's distance floor over
/// the face's uv box ([`scx_surface::Surface::distance_floor`], closed form on the analytic kinds); 0
/// where a floor proves nothing.
fn least(body: &Brep, faces: &[FaceId], p: Point3, want: f64) -> f64 {
    faces
        .iter()
        .map(|&f| {
            body.face(f)
                .and_then(|face| {
                    face.surface()
                        .distance_floor(p, face.uv_box().as_ref(), want)
                })
                .unwrap_or(0.0)
        })
        .fold(f64::INFINITY, f64::min)
}

/// The witness at the end of `chain`, reached from the sample `s`, certified (the pin's
/// `certified`): each ball's centre farther from every face than the step to the next, the
/// last one farther than `m.claim` from the offset faces; `None` where a bound falls short.
fn certified(
    body: &Brep,
    all: &[FaceId],
    walls: &[FaceId],
    s: Point3,
    chain: &[Point3],
    m: Margin,
) -> Option<WallRoom> {
    let (&first, &last) = (chain.first()?, chain.last()?);
    let step = (first - s).length();
    let gap = gap_of(step, least(body, all, first, step * (1.0 + gamma(4))));
    for (a, z) in chain.iter().zip(chain.iter().skip(1)) {
        let step = (*z - *a).length() * (1.0 + gamma(4));
        let floor = least(body, all, *a, step * (1.0 + 1e-6));
        if floor.is_nan() || floor <= step {
            return None;
        }
    }
    let clearance = least(body, walls, last, m.found);
    (clearance > m.claim).then_some(WallRoom::Room {
        centre: last,
        clearance,
        gap,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    fn room_of(body: &Brep, open: &[FaceId], wall: f64) -> Option<WallRoom> {
        wall_room(body, open, wall, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// A block of `size` from the origin.
    fn block(size: [f64; 3]) -> Brep {
        let doc = Document::default();
        scx_make::block(
            &Frame::WORLD,
            size.map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// The face of `b` whose box lies on `z = at`.
    fn face_at(b: &Brep, at: f64) -> FaceId {
        b.faces()
            .find(|f| {
                let bx = f.bounding_box().unwrap();
                (bx.min().z - at).abs() < 1e-3 && (bx.max().z - at).abs() < 1e-3
            })
            .unwrap()
            .id()
    }

    /// The witness, its clearance a lower bound of the closed form `exact` at it and above
    /// the wall, its path's unproved part under a millionth of the wall.
    fn shown(r: Option<WallRoom>, wall: f64, exact: impl Fn(Point3) -> f64) {
        match r {
            Some(WallRoom::Room {
                centre,
                clearance,
                gap,
            }) => {
                assert!((0.0..1e-6 * wall).contains(&gap), "{wall}: {gap}");
                assert!(clearance > wall, "{wall}: {clearance}");
                assert!(
                    clearance <= exact(centre) + 1e-9 * wall,
                    "{wall}: {clearance} {}",
                    exact(centre)
                );
            }
            other => panic!("{wall}: no room shown: {other:?}"),
        }
    }

    /// The pin's `an_open_block_has_room_up_to_its_half_width`: a 20 mm block open at the
    /// top has room for a wall of 9.9, proved that far from the four sides and the bottom;
    /// none is shown for 10.5.
    #[test]
    fn an_open_block_has_room_up_to_its_half_width() {
        let b = block([20.0; 3]);
        let open = [face_at(&b, 20.0)];
        shown(room_of(&b, &open, 9.9), 9.9, |c| {
            [c.x, 20.0 - c.x, c.y, 20.0 - c.y, c.z]
                .into_iter()
                .fold(f64::INFINITY, f64::min)
        });
        assert!(matches!(
            room_of(&b, &open, 10.5),
            Some(WallRoom::NotShown { .. })
        ));
    }

    /// The pin's `a_block_has_room_down_to_its_tolerance_whatever_its_size` and
    /// `a_cavity_is_kept_from_the_resolution_on`: a 60 x 40 x 25 block closed has room for a
    /// wall six zones short of half its height, and none for one four short or the half
    /// height itself, `needs` the wall and five zones, the deepest point found within a
    /// micrometre of the middle and never past it.
    #[test]
    fn a_closed_block_has_room_to_within_the_resolution_of_its_middle() {
        let b = block([60.0, 40.0, 25.0]);
        let zone = b.resolution().zone().mm();
        let wall = 12.5 - 6.0 * zone;
        shown(room_of(&b, &[], wall), wall, |c| c.z.min(25.0 - c.z));
        shown(room_of(&b, &[], 12.49), 12.49, |c| c.z.min(25.0 - c.z));
        for wall in [12.5, 12.5 - 4.0 * zone] {
            match room_of(&b, &[], wall) {
                Some(WallRoom::NotShown {
                    needs,
                    deepest: Some(deepest),
                    unproved: false,
                }) => {
                    assert_eq!(needs, wall + 5.0 * zone);
                    assert!(
                        deepest <= 12.5 + 1e-12 && deepest > 12.5 - 1e-3,
                        "{deepest}"
                    );
                }
                other => panic!("{wall}: {other:?}"),
            }
        }
    }

    /// The pin's `a_ball_has_room_inside_its_radius`.
    #[test]
    fn a_ball_has_room_inside_its_radius() {
        let doc = Document::default();
        let b = scx_make::sphere(
            &Frame::WORLD,
            Length::from_mm(10.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        shown(room_of(&b, &[], 9.0), 9.0, |c| {
            10.0 - (c - Point3::ORIGIN).length()
        });
        assert!(matches!(
            room_of(&b, &[], 10.5),
            Some(WallRoom::NotShown { .. })
        ));
    }

    /// The pin's `every_face_open_has_no_walls` and `a_wall_or_body_out_of_its_domain_is_refused`.
    #[test]
    fn every_face_open_has_no_walls_and_a_wall_out_of_its_domain_is_no_answer() {
        let b = block([20.0; 3]);
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        assert_eq!(room_of(&b, &all, 50.0), Some(WallRoom::NoWalls));
        for wall in [-1.0, 0.0, f64::NAN, f64::INFINITY] {
            assert_eq!(room_of(&b, &[], wall), None, "{wall}");
        }
    }

    /// A margin claiming `wall`, searched for at `need`.
    fn asked(wall: f64, need: f64) -> Margin {
        Margin {
            step: need,
            found: need,
            claim: wall,
        }
    }

    /// The pin's `a_witness_that_does_not_certify_is_passed_over`: a path leaving a ball does
    /// not certify, nor a last centre within the wall; the middle of a 20 mm block certifies
    /// for a wall six zones short of 10 and not for one half a zone short.
    #[test]
    fn a_witness_that_does_not_certify_is_passed_over() {
        let b = block([20.0; 3]);
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let s = Point3::new(10.0, 10.0, 0.0);
        let c0 = Point3::new(10.0, 10.0, 1.0);
        let far = Point3::new(10.0, 10.0, 16.0);
        assert_eq!(
            certified(&b, &all, &all, s, &[c0, far], asked(2.0, 2.1)),
            None
        );
        let mid = Point3::new(10.0, 10.0, 10.0);
        let up = Point3::new(10.0, 10.0, 7.0);
        assert_eq!(
            certified(&b, &all, &all, s, &[up, mid], asked(10.0, 10.01)),
            None
        );
        assert!(certified(&b, &all, &all, s, &[up, mid], asked(9.0, 9.01)).is_some());
        let zone = b.resolution().zone().mm();
        let shell = |wall| {
            certified(
                &b,
                &all,
                &all,
                s,
                &[up, mid],
                Margin::resolution(wall, zone),
            )
        };
        assert_eq!(shell(10.0 - 0.5 * zone), None);
        let Some(WallRoom::Room { clearance, .. }) = shell(10.0 - 6.0 * zone) else {
            panic!("the middle certifies for a wall six zones short of it");
        };
        assert!(clearance > 10.0 - zone && clearance <= 10.0, "{clearance}");
    }

    /// The pin's `the_gap_is_rounded_up`: a first ball exactly as far from the sample's face
    /// as its step has a gap above 0 (the step's rounding).
    #[test]
    fn the_gap_is_rounded_up() {
        let b = block([20.0; 3]);
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let s = Point3::new(10.0, 10.0, 0.0);
        let c0 = Point3::new(10.0, 10.0, 8.0);
        let Some(WallRoom::Room { gap, .. }) = certified(&b, &all, &all, s, &[c0], asked(7.0, 7.5))
        else {
            panic!("the witness certifies");
        };
        assert!(gap > 0.0 && gap < 1e-9, "{gap}");
    }

    #[test]
    fn a_step_as_long_as_its_bound_has_a_gap() {
        let g = gap_of(1.0, 1.0);
        assert!(g > 0.0, "{g}");
        assert_eq!(gap_of(1.0, 2.0), 0.0);
    }

    /// The room behind one face of `b` moved in by `wall` ([`face_offset_room`]).
    fn moved_room(b: &Brep, face: FaceId, wall: f64) -> Option<WallRoom> {
        face_offset_room(b, &[face], wall, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The pin's planar seed halving (`face_offset_room_of_proved`): the top of
    /// a fin 0.015 thick, 10 deep, moved in by 0.02. Its first climbing ball (radius 0.01, a
    /// thousand zones) does not fit across the fin, so it is halved to fit and the climb runs
    /// down the fin, a witness 0.02 under the top; the same faces asked as a shell's walls
    /// (no halving) show nothing.
    #[test]
    fn a_planar_face_moved_along_a_fin_thinner_than_the_first_ball_finds_its_room() {
        let b = block([0.015, 10.0, 10.0]);
        let top = face_at(&b, 10.0);
        let wall = 0.02;
        shown(moved_room(&b, top, wall), wall, |c| 10.0 - c.z);
        let open: Vec<FaceId> = b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .collect();
        assert!(matches!(
            room_of(&b, &open, wall),
            Some(WallRoom::NotShown { .. })
        ));
    }

    /// The pin's `sample_planar_trim` (bcef1715ac9): the top of a 10 mm block hollowed from
    /// above to walls 0.1 thick is a frame narrower than the uv grid's finest spacing, so the
    /// grid lands nothing on it; its interior lines do, and the room under the frame, moved in
    /// by 0.5 down its walls, is shown. Asked as a shell's wall (grid only) it is not.
    #[test]
    fn a_frame_narrower_than_the_grid_is_sampled_by_its_lines() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let outer = block([10.0, 10.0, 10.0]);
        let pocket = scx_make::block(
            &Frame::new(Point3::new(0.1, 0.1, 1.0), Vec3::Z, Vec3::X).unwrap(),
            [9.8, 9.8, 10.0].map(Length::from_mm),
            cx,
        )
        .unwrap()
        .body;
        let b = scx_boolean::boolean(&outer, &pocket, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let top = face_at(&b, 10.0);
        let wall = 0.5;
        shown(moved_room(&b, top, wall), wall, |c| 10.0 - c.z);
        let open: Vec<FaceId> = b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .collect();
        assert!(matches!(
            room_of(&b, &open, wall),
            Some(WallRoom::NotShown { deepest: None, .. })
        ));
    }

    /// The pin's `planar_climb_direction` (#32309): straight in while the plane through the
    /// nearest boundary point across `away` leaves room for the depth still wanted; else the
    /// bisector, which gains both depth and clearance; straight in where the boundary is
    /// beside the climb or the bisector has no direction.
    #[test]
    fn a_planar_climb_steers_round_a_boundary_ahead_only_when_it_is_nearer_than_the_depth() {
        let inward = Vec3::new(-1.0, 0.0, 0.0);
        // the nearest boundary point lies ahead and to the side, sqrt 2 away
        let away = Vec3::new(1.0, 1.0, 0.0);
        // ahead along the climb it is 1 off (its plane at x = c.x - 1): room for 0.5 more, not 4
        assert_eq!(planar_climb_direction(inward, away, 0.5), inward);
        let turned = planar_climb_direction(inward, away, 4.0);
        let gradient = away / away.length();
        assert!((turned.length() - 1.0).abs() < 1e-15);
        assert!(
            turned.dot(inward) > 0.0 && turned.dot(gradient) > 0.0,
            "{turned:?}"
        );
        let bisector = inward + gradient;
        assert!((turned - bisector / bisector.length()).length() < 1e-15);
        // beside the climb, or straight behind: straight in
        assert_eq!(
            planar_climb_direction(inward, Vec3::new(0.0, 3.0, 0.0), 4.0),
            inward
        );
        assert_eq!(
            planar_climb_direction(inward, Vec3::new(-1.0, 0.0, 0.0), 4.0),
            inward
        );
        // straight ahead and too near: the bisector has no direction
        assert_eq!(
            planar_climb_direction(inward, Vec3::new(1.0, 0.0, 0.0), 4.0),
            inward
        );
        assert_eq!(planar_climb_direction(inward, Vec3::ZERO, 4.0), inward);
    }
}
