// Written for solidcorex. Apache-2.0.
//! The two bands between the circles a cone and a ball centred on its axis cross in (PF4383:
//! the pin's `wall_strips::band_witness` and `rings`, #29896).
//!
//! A ball that stands out of a cone by a hair past the contact tolerance crosses its wall in
//! two circles close together, and between them a band of each surface lies within the
//! intersection tolerance of the other. A section's sides there read nothing (the surfaces
//! agree to the tolerance across it), and a point inside a band lies within the other
//! surface's tolerance, where a point query is sure of no side, or, read exactly, on the side
//! the band's middle happens to fall (with the ball a hair off the axis, the far side, and the
//! cone's band was read out of the ball while the ball's was in the cone: the difference was
//! not a closed solid). So each band takes the class of the region the other operand has beside
//! its own band there: inside the ball for the cone's band, on the cone's side away from the
//! ball's centre for the ball's. No other face of that operand may pass between the two bands'
//! middles; one that is not proved to stay clear leaves a region whose place is not told, and the
//! pair is refused.
//!
//! **The proof**, as the pin reads it, for a ball whose centre lies on the cone's axis; `t` is the
//! intersection tolerance. The band's piece is bounded by two circles about the axis
//! (each closed, with at most one run of other edges, a seam, from one to the other), and the
//! other operand has a piece bounded by the same two circles, each within half the sagitta of
//! the other's; every circle lies within half the sagitta of both surfaces. The sagitta of the
//! ball's arc between the circles is at most `2t`, and the band's middle lies more than half
//! the ball's radius from its centre. The cone's band then lies inside the ball and the ball's
//! outside the chord the cone's band is, each beside the other's face all along it.
//!
//! The pin asks for the region of a point a hundred intersection tolerances, 2e-3 mm, past the
//! band. Where the other operand has another wall nearer than that, the point is past it (PF11324).
//!
//! Deviations from the pin, both where scx builds a ball off the axis as the pin reads it
//! (`scx_ssi`'s coaxial pairs, PF4383) and the pin classifies the bands by its radial sectors
//! instead (it finds them coincident and drops one). The two circles are then not on the ball as
//! stored, nor, in general, on any ball: `scx_ssi` turns one meridian, the ball's circle with its
//! centre `moved` off the axis in the plane of the cone's seam, about the axis. The proof is of the
//! surface that turning gives, [`Turned`]: about the axis it is the same all round, so the order of
//! the two bands in one half plane is their order in each, and the witness is taken on it. With
//! `moved` 0 it is a ball on the axis. In every half plane its circle's centre is `moved` from the
//! axis and the ball's own `off` from it, so no point of the one is farther than `|moved| + off`
//! from the other. That sum is held to the resolution: the class is right for operands that near
//! those given, and no wall or gap it closes or opens is thicker.
//!
//! The places are enclosed from the numbers stored ([`About`]). A cone's origin may lie far down its
//! axis, where its radius, or the ball's height over it, is large and rounds by more than the bands are
//! apart: what is not known of a place counts against the proof, which then does not hold. So does
//! the rounding of the witness itself: a pair far off to the side has no coordinates fine enough to
//! put a point between its bands, and the point stored is read back in the section ([`laid`]). And the
//! seam may be split in two by the touch point where the ball's own seam circle meets the
//! cone at the band's middle.
//!
//! **A rod's wall** is read as a cone's whose radius does not change (PF12791), as the pin reads it.
//!
//! **A wall that ends inside the band** (PF12791, [`cut_short`]): a rod with its end in the middle of the
//! ball is crossed in the lower circle alone, and the band runs from there to the rim, which lies up to
//! the zone off the ball. The ball's half chord less the wall's radius is then not a chord's sagitta, but
//! it is known at the band's middle height from the two radii, and no crossing lies between the two
//! edges: the side there is the side of the whole band, and of each part a seam cuts it in, so no piece of
//! the other surface is matched. A piece of the wall is inside the ball and the
//! ball's piece out of the wall, as above.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::ball_wall::pair;
use crate::classify::{Class, class_of};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;
use crate::plane_strip::Between;
use crate::seam_strip::{BLOCK, looked, pay};

/// The length of the cross product of two unit axes within which they are parallel (the
/// pin's `PARALLEL`).
const PARALLEL: f64 = 1.0e-9;

/// Where a ball's centre lies by a cone's axis, enclosed from the numbers stored. Every height and
/// distance of a circle is read from the centre, which is near: the way from the cone's origin comes
/// in once, with all that is not known of it.
#[derive(Debug, Clone, Copy)]
struct About {
    centre: Point3,
    /// The cone's axis in its sense, as stored, and of unit length.
    axis: Vec3,
    unit: Vec3<Ivl>,
    /// From the axis to the centre, square to the axis.
    aside: Vec3<Ivl>,
    /// The cone's radius at the centre's height, and what it grows by over a unit of height.
    radius: Ivl,
    slope: Ivl,
}

impl About {
    /// `None` where `wall` is neither a cone nor a cylinder, a cone of slope 0 here, or the axis has no
    /// enclosed direction.
    fn of(wall: &Surface, centre: Point3) -> Option<Self> {
        let (frame, sense, radius, slope) = match wall {
            Surface::Cone(c) => (c.frame(), c.sense(), c.radius(), c.slope()),
            Surface::Cylinder(c) => (c.frame(), c.sense(), c.radius(), 0.0),
            _ => return None,
        };
        let axis = frame.z().as_vec() * sense.sign();
        let long = axis.map(Ivl::from).norm();
        let unit = axis.map(Ivl::from).unit()?;
        let over = from_to(frame.origin(), centre);
        let up = over.dot(unit);
        // the cone's own height counts lengths of the axis as stored
        let slope = Ivl::from(slope) / long;
        Some(Self {
            centre,
            axis,
            unit,
            aside: square_to(over, unit, up),
            radius: Ivl::from(radius.mm()) + slope * up,
            slope,
        })
    }

    /// How far the centre is from the axis at most.
    fn off(&self) -> f64 {
        self.aside.norm().hi
    }

    /// The cone's radius at `height` over the centre.
    fn wall(&self, height: impl Into<Ivl>) -> Ivl {
        self.radius + self.slope * height.into()
    }

    /// From the axis to `p`, square to the axis, and its height over the centre.
    fn place(&self, p: Point3) -> (Vec3<Ivl>, Ivl) {
        let from = from_to(self.centre, p);
        let height = from.dot(self.unit);
        let [a, b] = [self.aside, square_to(from, self.unit, height)];
        (Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z), height)
    }

    /// The unit direction from the axis to `p`, square to the axis; `None` for a place on it.
    fn towards(&self, p: Point3) -> Option<Vec3> {
        let v = self.place(p).0.map(Ivl::mid);
        let long = v.length();
        (long > 0.0).then(|| v / long)
    }

    /// The place `[r, h]` in the half plane of the axis towards `out`: `r` from the axis, `h` over the
    /// centre.
    fn at(&self, out: Vec3, [r, h]: [f64; 2]) -> Point3 {
        self.centre - self.aside.map(Ivl::mid) + out * r + self.axis * h
    }
}

/// From `a` to `b`, enclosed.
fn from_to(a: Point3, b: Point3) -> Vec3<Ivl> {
    let d = |a: f64, b: f64| Ivl::from(b) - Ivl::from(a);
    Vec3::new(d(a.x, b.x), d(a.y, b.y), d(a.z, b.z))
}

/// `v` without its part `along` the unit direction `unit`.
fn square_to(v: Vec3<Ivl>, unit: Vec3<Ivl>, along: Ivl) -> Vec3<Ivl> {
    Vec3::new(
        v.x - unit.x * along,
        v.y - unit.y * along,
        v.z - unit.z * along,
    )
}

/// A circle about the cone's axis: its distance from the axis, its height over the ball's
/// centre, a point of it, and how far a place of the edge may stand off the circle about the axis with
/// that radius and height: its own centre's distance from the axis, its plane's tilt over its radius,
/// and what is not known of its height.
#[derive(Debug, Clone, Copy)]
struct Ring {
    radius: f64,
    height: f64,
    point: Point3,
    loose: f64,
}

/// The surface the ball's meridian circle, of the ball's radius, sweeps about the cone's axis with
/// its centre `moved` from the axis, outward positive, at the height of the ball's own.
#[derive(Debug, Clone, Copy)]
struct Turned {
    radius: f64,
    moved: f64,
}

impl Turned {
    /// The height of a place at `radius` from the axis and `height` over the centre, out of the circle.
    fn over(&self, radius: impl Into<Ivl>, height: impl Into<Ivl>) -> Ivl {
        let across = radius.into() - Ivl::from(self.moved);
        (across.square() + height.into().square()).sqrt() - Ivl::from(self.radius)
    }

    /// The farthest a place of it stands from the ball, whose centre is `off` the axis; or the other
    /// way about.
    fn off_ball(&self, off: f64) -> f64 {
        self.moved.abs() + off
    }

    /// The surface both of `rings` lie on within `within`, their own looseness counted, and no farther
    /// than `zone` from the ball of `radius` whose centre is `off` the axis: the ball moved onto the
    /// axis where that is one, else the circle about the axis fitted to the rings.
    fn through(rings: [&Ring; 2], radius: f64, off: f64, within: f64, zone: f64) -> Option<Self> {
        let on_axis = Self { radius, moved: 0.0 };
        // moving the centre by `s` takes `s` times the slope of the ray off a circle's distance
        let slope = |r: &Ring| r.radius / fmath::hypot(r.radius, r.height);
        let [c, d] = rings.map(slope);
        let [e, h] = rings.map(|r| on_axis.over(r.radius, r.height).mid());
        let moved = (e * c + h * d) / (c * c + d * d);
        [on_axis, Self { radius, moved }].into_iter().find(|t| {
            t.off_ball(off) <= zone
                && rings
                    .iter()
                    .all(|r| t.over(r.radius, r.height).mag() + r.loose <= within)
        })
    }
}

/// The two bands between `rings`, in a half plane of the axis.
#[derive(Debug, Clone, Copy)]
struct Bands {
    on: Turned,
    /// The middle of the chord between the rings, or the wall's place at their middle height
    /// ([`cut_short`]), from the axis and over the ball's centre: a place of the cone's band.
    chord: [f64; 2],
    /// The direction out of the surface's circle through it.
    out: [f64; 2],
    /// The arc's height over the chord there, at least.
    apart: f64,
}

impl Bands {
    /// The place of the surface's band straight out from the chord's middle.
    fn arc(&self) -> [f64; 2] {
        let Turned { radius, moved } = self.on;
        [moved + self.out[0] * radius, self.out[1] * radius]
    }
}

/// The bands of the module's proof between `low` and `high`: of a ball of `radius`, its centre `off` the
/// axis, and of the cone, whose radius at a height over that centre is `wall`. `None` where the proof
/// does not hold.
fn bands(
    [low, high]: [&Ring; 2],
    radius: f64,
    off: f64,
    wall: impl Fn(f64) -> Ivl,
    zone: f64,
) -> Option<Bands> {
    let less = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    let whole = less(low.radius, high.radius).square() + less(low.height, high.height).square();
    let (half, r) = (whole * Ivl::from(0.25), Ivl::from(radius));
    // half² / (R + √(R² − half²)), the sagitta
    let apart = half / (r + (r.square() - half).sqrt());
    if !apart.is_finite() || apart.hi > 4.0 * zone {
        return None;
    }
    let apart = apart.lo;
    let within = 0.5 * apart;
    let on = Turned::through([low, high], radius, off, within, zone)?;
    let on_wall = |r: &&Ring| (wall(r.height) - Ivl::from(r.radius)).mag() + r.loose <= within;
    if ![low, high].iter().all(on_wall) {
        return None;
    }
    let chord = [
        0.5 * (low.radius + high.radius),
        0.5 * (low.height + high.height),
    ];
    // from the circle's own centre
    let far = fmath::hypot(chord[0] - on.moved, chord[1]);
    if far <= 0.5 * radius {
        return None;
    }
    let out = [(chord[0] - on.moved) / far, chord[1] / far];
    Some(Bands {
        on,
        chord,
        out,
        apart,
    })
}

/// The two bands between `low` and `high`, one of them the wall's own end inside the ball and so off it
/// (the module's last proof); the rest as [`bands`]. `None` where the ball is not proved to stand out of
/// the wall at their middle height, either stands farther than `within` from one of the two, or the ball
/// stands farther out of the wall than that between them.
fn cut_short(
    [low, high]: [&Ring; 2],
    radius: f64,
    off: f64,
    [level, slope]: [Ivl; 2],
    within: f64,
) -> Option<Bands> {
    let wall = |h: Ivl| level + slope * h;
    let on = Turned { radius, moved: 0.0 };
    let near = |r: &&Ring| {
        on.over(r.radius, r.height).mag() + r.loose + off <= within
            && (wall(r.height.into()) - Ivl::from(r.radius)).mag() + r.loose <= within
    };
    if ![low, high].iter().all(near) {
        return None;
    }
    let height = 0.5 * (low.height + high.height);
    let chord = [wall(height.into()).mid(), height];
    let far = fmath::hypot(chord[0], chord[1]);
    if far <= 0.5 * radius {
        return None;
    }
    // The ball stands farthest out where the wall's line is nearest its middle, and less and less to
    // either side: farther than `within` anywhere, it is no band (a post whose two rims are on one ball).
    // That height, held between the two edges wherever they are, lies in `nearest`, so the wall's distance
    // over all of `nearest` encloses the least.
    let foot = -(level * slope) / (Ivl::from(1.0) + slope.square());
    let (from, to) = (low.height - low.loose, high.height + high.loose);
    let held = |h: f64| h.max(from).min(to);
    let nearest = Ivl::new(held(foot.lo), held(foot.hi));
    if !foot.is_finite() || round_up((-on.over(wall(nearest), nearest)).hi + off) > within {
        return None;
    }
    // how far out of the wall's place there the ball is, wherever its centre is within `off`
    let apart = (-on.over(wall(height.into()), height)).lo - off;
    (apart > 0.0 && off <= 0.25 * apart).then_some(Bands {
        on,
        chord,
        out: [chord[0] / far, chord[1] / far],
        apart,
    })
}

/// The witness of the bands `found` as it is stored, in the half plane of the axis towards `out`: the
/// middle of the ball's band (`ball`), out of the cone's on the surface the proof is of, or of the
/// cone's. `None` where its coordinates are too coarse for its place.
///
/// The point stored is read back in the section. It has to be within half the sagitta of its place there
/// and still on its side of the other band, by more than the coordinates of a point beside it, such as
/// its foot, round.
fn laid(about: &About, found: &Bands, out: Vec3, ball: bool) -> Option<Point3> {
    let on = if ball { found.arc() } else { found.chord };
    let p = about.at(out, on);
    let (aside, height) = about.place(p);
    let radius = aside.norm();
    let [r, h] = [radius - Ivl::from(on[0]), height - Ivl::from(on[1])];
    let moved = (r.square() + h.square()).sqrt().hi;
    let grain = gamma(4) * (p.x.abs() + p.y.abs() + p.z.abs());
    let beyond = if ball {
        radius - about.wall(height)
    } else {
        -found.on.over(radius, height)
    };
    // a step of `grain` takes at most this much off either distance
    let step = grain * (1.0 + about.slope.mag());
    (moved + grain <= 0.5 * found.apart && beyond.lo > step).then_some(p)
}

/// Where the draft face `f` of `side` and a piece of the other operand are the two bands (the
/// module's proof): the class `f` takes, by the region the other operand has beside its band;
/// `None` where they are not proved to be. `owner` names each draft face's operand face, by side.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] on the two faces where another face of the other
/// operand is not proved to stay clear of the space between the bands; those of the feet.
// perf: one surface-kind check for a face on no cone, cylinder or ball; for one on any, such a
// check per face of the other operand up to its own, a unit of work for up to 64, and one more for each that
// makes a ball and a wall; the rings read only where a wall meets a ball
// centred on its axis; for a band, one walk of the other's face boxes about a point.
pub(crate) fn band_class(
    between: &mut Between<'_>,
    m: &Imprint,
    owner: &BTreeMap<FaceId, (Side, FaceId)>,
    side: Side,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Class>, BooleanError> {
    let ops = between.ops;
    let Some(&(_, mine)) = owner.get(&f).filter(|o| o.0 == side) else {
        return Ok(None);
    };
    let Some(Beside {
        faces: [mine, g],
        middle,
        away,
        short,
    }) = beside(ops, m, (side, mine), f, budget, stop)?
    else {
        return Ok(None);
    };
    let (other, defect) = (side.other(), || BooleanError::Defect(BooleanDefect::Draft));
    let across = ops.of(other).face(g).ok_or_else(defect)?;
    let faces = match side {
        Side::A => [mine, g],
        Side::B => [g, mine],
    };
    let refused = || BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces });
    let Some(foot) = between.foot(other, across, middle, budget, stop)? else {
        // no piece was matched there: the other face may end before the band, which is then none
        return if short { Ok(None) } else { Err(refused()) };
    };
    if !between.clear(other, g, [foot.point, middle], budget, stop)? {
        return Err(refused());
    }
    let normal = across
        .surface()
        .normal(foot.uv, [Approach::Above; 2])
        .ok_or_else(refused)?;
    let on = if normal.dot(away) > 0.0 {
        FaceSide::Front
    } else {
        FaceSide::Back
    };
    let region = across.shell(on).region().id();
    Ok(Some(class_of(ops.of(other), region)))
}

/// A band by its pair.
struct Beside {
    /// The operand's face the band is a piece of, then the other operand's it lies beside.
    faces: [FaceId; 2],
    /// The band's middle on its own surface, over a point of its low circle.
    middle: Point3,
    /// The direction off the other face the band lies in there.
    away: Vec3,
    /// Whether the wall ends inside the band ([`cut_short`]), so that no piece of the other face is known
    /// to lie beside it.
    short: bool,
}

/// The pair the module's proof gives the draft face `f`, a piece of `side`'s face `mine`; `None`
/// where the proof does not hold. The faces of the other operand are paid for before they are looked at,
/// whatever their kind: a unit for up to [`BLOCK`] of them, and one for each whose place about the axis is read.
///
/// # Errors
///
/// Out of budget, or stopped.
fn beside(
    ops: Operands<'_>,
    m: &Imprint,
    (side, mine): (Side, FaceId),
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Beside>, BooleanError> {
    // A band is on a cone, a cylinder or a ball: no other face is held against the other operand's.
    if !m.draft.face(f).is_some_and(|f| {
        matches!(
            f.surface(),
            Surface::Cone(_) | Surface::Cylinder(_) | Surface::Sphere(_)
        )
    }) {
        return Ok(None);
    }
    let zone = ops.a.resolution().zone().mm();
    // the pin's `xsect_tol_3d` at normal size: twice the zone tolerance
    let reach = 2.0 * zone;
    let Some(own) = ops.of(side).face(mine) else {
        return Ok(None);
    };
    // The pieces are in order of side: the other operand's alone, not past all of this one's.
    let other = side.other();
    let theirs = m.pieces.range((other, FaceId::from_raw(0))..);
    let theirs = theirs.take_while(|(k, _)| k.0 == other);
    for (i, (&(_, g), pieces)) in theirs.enumerate() {
        if i.is_multiple_of(BLOCK) {
            stop.check()?;
            budget.charge(1)?;
        }
        let Some(wall) = ops.of(other).face(g) else {
            continue;
        };
        if !pair(own.surface(), wall.surface()) {
            continue;
        }
        budget.charge(1)?;
        let (cone, ball, towards) = match (own.surface(), wall.surface()) {
            (c, Surface::Sphere(b)) => (c, b, -1.0),
            (Surface::Sphere(b), c) => (c, b, 1.0),
            _ => continue,
        };
        let Some(about) = About::of(cone, ball.frame().origin()) else {
            continue;
        };
        let (radius, off) = (ball.radius().mm(), about.off());
        // (an unbounded one is not within it either)
        if off.is_nan() || off > zone {
            continue;
        }
        let mut proved = None;
        if let Some([low, high]) = rings(m, f, &about, reach, budget, stop)?
            && let Some(found) = bands([&low, &high], radius, off, |h| about.wall(h), zone)
        {
            let same = |a: &Ring, b: &Ring| {
                fmath::hypot(a.radius - b.radius, a.height - b.height) + a.loose + b.loose
                    <= 0.5 * found.apart
            };
            // the same circles bound a piece of the other surface
            for (i, &p) in pieces.iter().enumerate() {
                pay(i, budget, stop)?;
                if rings(m, p, &about, reach, budget, stop)?
                    .is_some_and(|[a, b]| same(&low, &a) && same(&high, &b))
                {
                    proved = Some((low, found, false));
                    break;
                }
            }
        }
        if proved.is_none()
            && let Some([low, high]) = arcs(m, f, &about, reach, budget, stop)?
        {
            let line = [about.radius, about.slope];
            proved = cut_short([&low, &high], radius, off, line, reach).map(|b| (low, b, true));
        }
        let Some((low, found, short)) = proved else {
            continue;
        };
        // (the circle's centre may be off the axis, so its radius is not the point's way out)
        let Some(out) = about.towards(low.point) else {
            continue;
        };
        let Some(middle) = laid(&about, &found, out, towards > 0.0) else {
            continue;
        };
        return Ok(Some(Beside {
            faces: [mine, g],
            middle,
            away: (out * found.out[0] + about.axis * found.out[1]) * towards,
            short,
        }));
    }
    Ok(None)
}

/// The two circles about the axis of `about` that bound the draft face `f`, the lower
/// first, where its edges are those, each closed (one edge, or arcs that meet end to end all
/// round), and at most one run of edges from one to the other, a seam ([`seam_across`]);
/// `None` otherwise (the pin's `rings`).
fn rings(
    m: &Imprint,
    f: FaceId,
    about: &About,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Ring; 2]>, BooleanError> {
    let found = circles(m, f, about, ([reach, reach], false), budget, stop)?;
    let Some(([(low, low_ends), (high, high_ends)], seams)) = found else {
        return Ok(None);
    };
    if low.radius <= 0.0 || high.radius <= 0.0 {
        return Ok(None);
    }
    let ends = low_ends.values().chain(high_ends.values());
    let open = looked(ends, budget, stop, |n| *n != 2)?;
    let whole = !open && seam_across(&seams, &low_ends, &high_ends, budget, stop)?;
    Ok(whole.then_some([low, high]))
}

/// The two circles about the axis of `about` the draft face `f` runs between, the lower first, each
/// whole or a part of it: every other edge of `f` runs from the one to the other. Two circles nearer
/// than [`rings`] tells apart are two here (PF12791: a crossing 1.2e-5 below a rod's rim).
// perf: the face's edges read once more where they make no [`rings`] of a proof.
fn arcs(
    m: &Imprint,
    f: FaceId,
    about: &About,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Ring; 2]>, BooleanError> {
    let found = circles(m, f, about, ([reach, 0.25 * reach], true), budget, stop)?;
    let Some(([(low, low_ends), (high, high_ends)], seams)) = found else {
        return Ok(None);
    };
    if low.radius <= 0.0 || high.radius <= 0.0 {
        return Ok(None);
    }
    let astray = looked(&seams, budget, stop, |[v, w]| {
        let up = low_ends.contains_key(v) && high_ends.contains_key(w);
        let down = low_ends.contains_key(w) && high_ends.contains_key(v);
        !(up || down)
    })?;
    Ok((!astray).then_some([low, high]))
}

/// The ends of a circle's arcs, each with how many of them end there.
type Ends = BTreeMap<VertexId, usize>;

/// A circle about the axis with the ends of the arcs of it that bound a face.
type Arcs = (Ring, Ends);

/// Two circles, the lower first, and the ends of a face's other edges.
type Circles = ([Arcs; 2], Vec<[VertexId; 2]>);

/// The two circles about the axis of `about` that bound the draft face `f`, the lower first, and the
/// ends of its other edges; `None` where there are not two. A circle stands within `reach` of the
/// axis, and arcs within `one` of each other are of one. A pole's edge is passed over where `poles`, and
/// else makes it `None`.
///
/// # Errors
///
/// Out of budget, or stopped.
// perf: one unit and a set lookup per use of an edge; a third circle ends the walk.
fn circles(
    m: &Imprint,
    f: FaceId,
    about: &About,
    ([reach, one], poles): ([f64; 2], bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Circles>, BooleanError> {
    let Some(face) = m.draft.face(f) else {
        return Ok(None);
    };
    let mut found: Vec<Arcs> = Vec::with_capacity(2);
    let mut seams: Vec<[VertexId; 2]> = Vec::new();
    let mut edges = BTreeSet::new();
    for (i, u) in face.uses().enumerate() {
        pay(i, budget, stop)?;
        let Some(e) = u.edge() else {
            return Ok(None);
        };
        if !edges.insert(e.id()) {
            continue;
        }
        let ends = e.ends();
        let Some(shape) = e.shape() else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = shape else {
            // a pole on the rim is a point of it
            if poles {
                continue;
            }
            return Ok(None);
        };
        let ring = match curve {
            Curve::Circle(c) => {
                let (aside, height) = about.place(c.frame().origin());
                let normal = c.frame().z().as_vec().map(Ivl::from);
                let tilt = about.unit.cross(normal).norm().hi;
                let beside = aside.norm().hi;
                let level = height.mid();
                let unsure = (height - Ivl::from(level)).mag();
                (tilt <= PARALLEL && beside <= reach).then_some((
                    c.radius().mm(),
                    level,
                    beside + tilt * c.radius().mm() + unsure,
                ))
            }
            _ => None,
        };
        let Some((radius, height, loose)) = ring else {
            seams.push(ends);
            continue;
        };
        let point = curve.point(0.5 * (interval.min() + interval.max()));
        let known = found.len();
        match found
            .iter_mut()
            .find(|(r, _)| fmath::hypot(r.radius - radius, r.height - height) <= one)
        {
            // an arc of the same circle, which may stand off the first read of it
            Some((r, vs)) => {
                let from = fmath::hypot(r.radius - radius, r.height - height);
                r.loose = r.loose.max(from + loose);
                for v in ends {
                    *vs.entry(v).or_default() += 1;
                }
            }
            None if known == 2 => return Ok(None),
            None => found.push((
                Ring {
                    radius,
                    height,
                    point,
                    loose,
                },
                ends.into_iter().fold(Ends::new(), |mut all, v| {
                    *all.entry(v).or_default() += 1;
                    all
                }),
            )),
        }
    }
    found.sort_by(|a, b| a.0.height.total_cmp(&b.0.height));
    Ok(<[Arcs; 2]>::try_from(found).ok().map(|two| (two, seams)))
}

/// Whether `seams` is no edge, or one run of edges end to end from a vertex of the low circle
/// to one of the high circle through vertices of neither. The pin's seam is one edge; here a
/// curve-surface contact on the seam (the ball's seam circle touching the cone at the band's
/// middle, a tangent point) splits it in two.
///
/// # Errors
///
/// Out of budget, or stopped.
// perf: a unit of work per end of an edge, and per vertex they end in.
fn seam_across(
    seams: &[[VertexId; 2]],
    low: &Ends,
    high: &Ends,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if seams.is_empty() {
        return Ok(true);
    }
    let mut count = Ends::new();
    for (i, v) in seams.iter().flatten().enumerate() {
        pay(i, budget, stop)?;
        *count.entry(*v).or_default() += 1;
    }
    let (mut lows, mut highs) = (0, 0);
    for (i, (v, n)) in count.iter().enumerate() {
        pay(i, budget, stop)?;
        match (n, low.contains_key(v), high.contains_key(v)) {
            (1, true, false) => lows += 1,
            (1, false, true) => highs += 1,
            (2, false, false) => {}
            _ => return Ok(false),
        }
    }
    Ok(lows == 1 && highs == 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::hinged::{met, prism};
    use crate::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Cone;
    use scx_testkit::bodies::made::{cylinder, sphere};

    const ZONE: f64 = 1e-5;

    fn ring([radius, height]: [f64; 2], loose: f64) -> Ring {
        Ring {
            radius,
            height,
            point: Point3::ORIGIN,
            loose,
        }
    }

    /// A ball of 10, its centre `off` the axis towards the seam, and the cone that cuts its circle there
    /// `s` inside its top: the two rings, the cone's radius by height, and the ball's radius.
    fn cut(off: f64, s: f64) -> ([[f64; 2]; 2], impl Fn(f64) -> Ivl) {
        let (radius, q) = (10.0, 0.01_f64);
        let l = radius - s;
        let h = (s * (2.0 * radius - s)).sqrt();
        let c = (1.0 - q * q).sqrt();
        let at = |t: f64| [off + c * l + t * h * q, -q * l + t * h * c];
        ([at(-1.0), at(1.0)], move |z: f64| {
            Ivl::from(off + l / c + q / c * z)
        })
    }

    /// The review's body (1374L): a ball 4e-6 off the axis towards the seam, cut 2e-6 inside its top
    /// there. No ball within the resolution of it holds both circles all round. The surface its
    /// meridian sweeps does, in every half plane alike, and is nowhere farther than 8e-6 from it.
    #[test]
    fn the_bands_of_a_ball_off_the_axis_are_of_its_meridian_turned() {
        let (off, s) = (4e-6, 2e-6);
        let (rings, wall) = cut(off, s);
        let [low, high] = rings.map(|r| ring(r, 1e-15));
        // as the review finds: the ring's farthest place from any centre so near
        for [r, z] in rings {
            assert!(fmath::hypot(r, z.abs() - ZONE) - 10.0 > 3.89e-6);
        }
        let b = bands([&low, &high], 10.0, off, &wall, ZONE).unwrap();
        assert!((b.on.moved - off).abs() < 1e-11, "{b:?}");
        assert!((b.apart - s).abs() < 1e-11, "{b:?}");
        // the witnesses: on the cone inside the circle by the sagitta, and on the circle outside the cone
        assert!((b.on.over(b.chord[0], b.chord[1]).mid() + s).abs() < 1e-11);
        assert!((wall(b.chord[1]).mid() - b.chord[0]).abs() < 1e-11);
        let arc = b.arc();
        assert!(b.on.over(arc[0], arc[1]).mag() < 1e-11);
        assert!(arc[0] - wall(arc[1]).mid() > 0.9 * s);
        // all round, what is told of the surface, and how far the ball as stored is from it
        let mut most = 0.0_f64;
        for i in 0..360 {
            let (sin, cos) = fmath::sin_cos(f64::from(i).to_radians());
            for k in -50..=50 {
                let (y, x) = fmath::sin_cos(f64::from(k) * 0.03);
                let [r, z] = [b.on.moved + 10.0 * x, 10.0 * y];
                let d = Point3::new(r * cos, r * sin, z).distance(Point3::new(off, 0.0, 0.0));
                most = most.max((d - 10.0).abs());
            }
        }
        assert!(
            most > 7.9e-6 && most <= b.on.off_ball(off) + 1e-13,
            "{most:e}"
        );
    }

    /// Off by more than half the resolution the turned surface may stand past the resolution from the
    /// ball, and nothing is told; nor where the rings' own places are as loose as their distance. A ball
    /// off across the seam, whose rings are of the ball on the axis, is told up to the resolution.
    #[test]
    fn bands_past_what_is_proved_are_none() {
        let read = |off: f64, seam: f64, loose: [f64; 2]| {
            let (rings, wall) = cut(seam, 2e-6);
            let [low, high] = [ring(rings[0], loose[0]), ring(rings[1], loose[1])];
            bands([&low, &high], 10.0, off, &wall, ZONE)
        };
        assert!(read(4.9e-6, 4.9e-6, [0.0; 2]).is_some());
        assert!(read(5.1e-6, 5.1e-6, [0.0; 2]).is_none());
        assert!(read(4e-6, -4e-6, [0.0; 2]).is_some());
        assert!(read(4e-6, 4e-6, [9e-7; 2]).is_some());
        assert!(read(4e-6, 4e-6, [1.1e-6, 0.0]).is_none());
        assert!(read(4e-6, 4e-6, [0.0, 1.1e-6]).is_none());
        assert_eq!(read(9e-6, 0.0, [0.0; 2]).unwrap().on.moved, 0.0);
        assert!(read(1.1e-5, 0.0, [0.0; 2]).is_none());
    }

    /// PF12791: a rod of radius 5 that ends about the middle of a ball a hair wider is a band from the lower
    /// circle to its rim. A post of radius 4 with both rims on a ball of 5 is none, 1 deep between them.
    #[test]
    fn a_band_cut_short_is_thin_all_the_way() {
        let ring = |radius: f64, height: f64| Ring {
            radius,
            height,
            point: Point3::new(radius, 0.0, height),
            loose: 0.0,
        };
        let within = 2.0 * ZONE;
        let half = (1e-9 * (10.0 + 1e-9_f64)).sqrt();
        let rim = [ring(5.0, -half), ring(5.0, 0.0)];
        let found = cut_short(
            [&rim[0], &rim[1]],
            5.0 + 1e-9,
            0.0,
            [Ivl::from(5.0), Ivl::from(0.0)],
            within,
        );
        assert!(found.is_some_and(|b| b.apart > 0.0 && b.apart < 1e-9));
        let post = [ring(4.0, -3.0), ring(4.0, 3.0)];
        let found = cut_short(
            [&post[0], &post[1]],
            5.0,
            0.0,
            [Ivl::from(4.0), Ivl::from(0.0)],
            within,
        );
        assert!(found.is_none());
        // the ends within the reach, the middle past it
        let half = (3e-5 * (10.0 + 3e-5_f64)).sqrt();
        let wide = [ring(5.0, -half), ring(5.0, half)];
        let found = cut_short(
            [&wide[0], &wide[1]],
            5.0 + 3e-5,
            0.0,
            [Ivl::from(5.0), Ivl::from(0.0)],
            within,
        );
        assert!(found.is_none());
        // on a cone the ball stands farthest out off the middle, at -k r / (1 + k²): the wall's line
        // `d` nearer the ball's middle than the ball's radius, the bar passed at either side of `d`
        for slope in [0.2_f64, -0.2, 3.0] {
            let long = (1.0 + slope * slope).sqrt();
            let (ball, foot) = (5.0, -slope * 5.0 / long);
            let try_at = |d: f64, off: f64| {
                let line = [Ivl::from((ball - d) * long), Ivl::from(slope)];
                // both rims past the foot on one side of it, or about it
                let at = |h: f64| ring((ball - d) * long + slope * h, h);
                let ends = [at(foot - 1e-4), at(foot + 3e-4)];
                cut_short([&ends[0], &ends[1]], ball, off, line, within).is_some()
            };
            assert!(try_at(within - 1e-12, 0.0), "{slope}");
            assert!(!try_at(within + 1e-12, 0.0), "{slope}");
            assert!(!try_at(within - 1e-12, 2e-12), "{slope}");
        }
    }

    /// A cone of slope 1 whose reference circle, `far` over its apex's height, is `far` in radius.
    fn cone(far: f64) -> Cone {
        let origin = Point3::new(0.0, 0.0, far - 14.0);
        let frame = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
        let k = fmath::tan(core::f64::consts::FRAC_PI_4);
        let radius = Length::from_mm(far * k);
        Cone::new(frame, radius, core::f64::consts::FRAC_PI_4, Sense::Forward).unwrap()
    }

    /// The review's control (1376S): a cone whose origin is 2^39 along its axis, and a ball beside its
    /// apex 25e-6 up it, of which the difference of the heights keeps nothing. Read in plain numbers
    /// the circles are on both surfaces; on the cone as stored the ball lies inside by more than the
    /// resolution, all of it. What rounds away counts, and nothing is told. From an origin that is near
    /// the same bands are told where they are there, and not with the ball so far in.
    #[test]
    fn a_cone_from_far_down_its_axis_is_not_met_by_rounding() {
        let d = 82.0 / 16384.0;
        let radius = fmath::hypot(7.0 + d, 7.0 - d);
        let rings = [[7.0 - d, -7.0 - d], [7.0 + d, -7.0 + d]].map(|r| ring(r, 0.0));
        let read = |far: f64, z: f64| {
            let about = About::of(&Surface::Cone(cone(far)), Point3::new(0.0, 0.0, z)).unwrap();
            let [low, high] = &rings;
            bands([low, high], radius, about.off(), |h| about.wall(h), ZONE)
        };
        let far = 549_755_813_888.0;
        // the plain reading: both circles on the cone
        let c = cone(far);
        let up = 25e-6 - c.frame().origin().z;
        for r in &rings {
            assert_eq!(c.radius().mm() + c.slope() * (up + r.height), r.radius);
        }
        // and the place: the ball's farthest point towards the wall, inside it
        let inside = (14.0 + 25e-6) / 2.0_f64.sqrt() - radius;
        assert!((inside - 1.514_735e-5).abs() < 1e-10, "{inside:e}");
        assert!(read(far, 25e-6).is_none());
        assert!(read(far, 0.0).is_none());
        for far in [16.0, 1024.0, 131_072.0] {
            assert!(read(far, 0.0).is_some(), "{far}");
            assert!(read(far, 25e-6).is_none(), "{far}");
        }
    }

    /// The ball's distance from a long way down a leaning axis is enclosed: near, it is the distance;
    /// far out it is past the resolution whatever the plain numbers give.
    #[test]
    fn a_ball_far_along_a_leaning_axis_is_not_said_to_be_on_it() {
        let axis = Vec3::new(1.0, 2.0, 3.0);
        let off = |far: f64| {
            let frame = Frame::new(Point3::ORIGIN, axis, Vec3::new(-2.0, 1.0, 0.0)).unwrap();
            let c = Cone::new(frame, Length::from_mm(1.0), 0.5, Sense::Forward).unwrap();
            let z = frame.z().as_vec();
            let across = z.cross(Vec3::X).normalized().unwrap().as_vec();
            let p = Point3::ORIGIN + z * far + across * 4e-6;
            About::of(&Surface::Cone(c), p).unwrap().off()
        };
        assert!((off(10.0) - 4e-6).abs() < 1e-13);
        assert!((off(1e5) - 4e-6).abs() < 1e-9);
        assert!(off(1e12) > ZONE);
    }

    /// The witness is as far from the axis as the proof reads it, though the circle it is laid over has
    /// its centre off the axis, by more than nothing and less than the bands are apart.
    #[test]
    fn a_witness_is_laid_from_the_axis_and_not_from_the_circle_s_centre() {
        let about = About::of(&Surface::Cone(cone(16.0)), Point3::new(3e-6, 0.0, 0.0)).unwrap();
        let low = Point3::new(7.0 + 1e-6, 0.0, -7.0);
        let out = about.towards(low).unwrap();
        assert!((out.length() - 1.0).abs() < 1e-15);
        let p = about.at(out, [7.0, -7.0]);
        assert!(p.distance(Point3::new(7.0, 0.0, -7.0)) < 1e-14, "{p:?}");
        assert!(about.towards(Point3::new(0.0, 0.0, 5.0)).is_none());
    }

    /// The review's control (1378C): the bands of a cone and a ball near its reference circle, both moved
    /// sideways. At 2^39 the coordinates step by 6e-5 or more: the circles fit all the same, but the
    /// ball's witness, 3.6e-6 out of the cone, would be stored 3.8e-5 inside it. It is not laid there, for
    /// either band and whichever way the pair is moved. Where the coordinates can hold it, it is, on its
    /// side; from an origin far down the axis nothing is told before.
    #[test]
    fn a_witness_is_laid_only_where_its_coordinates_can_hold_it() {
        let (r, d) = (7.000_04, 82.0 / 16384.0);
        let radius = fmath::hypot(r + d, r - d);
        let rings = [[r - d, -r - d], [r + d, -r + d]].map(|x| ring(x, 0.0));
        let read = |by: Vec3, up: f64| {
            let centre = Point3::ORIGIN + by;
            let frame = Frame::new(centre + Vec3::Z * up, Vec3::Z, Vec3::X).unwrap();
            let k = core::f64::consts::FRAC_PI_4;
            let size = Length::from_mm(2.0 * r + up * fmath::tan(k));
            let c = Cone::new(frame, size, k, Sense::Forward).unwrap();
            let about = About::of(&Surface::Cone(c), centre).unwrap();
            let [low, high] = &rings;
            let found = bands([low, high], radius, about.off(), |h| about.wall(h), ZONE);
            (about, found)
        };
        let far = 549_755_813_888.0;
        // what a plain sum keeps of the ball's witness: 7 of its 7.00004, inside the cone
        let (about, found) = read(Vec3::X * far, 0.0);
        let [a, h] = found.unwrap().arc();
        let outside = a - about.wall(h).mid();
        assert!((outside - 3.578_39e-6).abs() < 1e-10, "{outside:e}");
        let p = about.at(Vec3::X, [a, h]);
        let inside = about.wall(p.z).mid() - (p.x - far);
        assert!((inside - 3.821_08e-5).abs() < 1e-9, "{inside:e}");

        let ways = [Vec3::X, Vec3::new(0.6, -0.8, 0.0)];
        for ball in [true, false] {
            for by in [Vec3::X, Vec3::Y, Vec3::new(1.0, -1.0, 0.0)] {
                for out in ways.into_iter().chain(ways.map(|v| v * -1.0)) {
                    let (about, found) = read(by * far, 0.0);
                    assert!(laid(&about, &found.unwrap(), out, ball).is_none());
                    for near in [0.0, 1.0, 1e3, 1.3e5, 1e7] {
                        let (about, found) = read(by * near, 0.0);
                        let p = laid(&about, &found.unwrap(), out, ball).unwrap();
                        let v = p - (Point3::ORIGIN + by * near);
                        let at = fmath::hypot(v.x, v.y);
                        let over = at - (2.0 * r + v.z);
                        let past = fmath::hypot(at, v.z) - radius;
                        let sided = if ball { over > 3.5e-6 } else { past < -2.5e-6 };
                        assert!(sided, "{near} {ball} {over:e} {past:e}");
                    }
                }
            }
        }
        assert!(read(Vec3::ZERO, far).1.is_none());
        let (about, found) = read(Vec3::ZERO, 1024.0);
        assert!(laid(&about, &found.unwrap(), Vec3::X, true).is_some());
    }

    /// `beside` for the wall of a rod of 1 about Z and `b`, whose faces are all told to be none of a band's:
    /// its answer and its work with `limit` units, and the stop as it is.
    fn against(b: &Brep, limit: u64, stop: &Stop) -> (Result<bool, BooleanError>, u64) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let frame = Frame::new(Point3::new(0.0, 0.0, -50.0), Vec3::Z, Vec3::X).unwrap();
        let rod = cylinder(&frame, mm(1.0), mm(1.0), &doc).unwrap().body;
        let ops = Operands { a: &rod, b };
        let (_, m) = met(ops);
        let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let wall = rod.faces().find(round).unwrap().id();
        let &[piece] = m.pieces[&(Side::A, wall)].as_slice() else {
            panic!("the rod's wall is cut");
        };
        let mut budget = Budget::new(limit);
        let found = beside(ops, &m, (Side::A, wall), piece, &mut budget, stop);
        (found.map(|b| b.is_some()), budget.used())
    }

    /// Every face of the other operand that a wall's piece is held against is paid for before it is read: one
    /// unit for up to 64, and one for each ball, though about another axis; one unit short and a stop come
    /// out as themselves.
    #[test]
    fn the_faces_a_band_is_not_beside_are_paid_for() {
        let doc = Document::default();
        let post = |n: u32| {
            let at = |k: u32| {
                let (s, c) = fmath::sin_cos(f64::from(k) * core::f64::consts::TAU / f64::from(n));
                [100.0 + 20.0 * c, 20.0 * s]
            };
            prism(&(0..n).map(at).collect::<Vec<_>>(), [0.0, 5.0])
        };
        let balls = |n: u32| {
            let ball = |k: u32| {
                let at = Point3::new(10.0 + 5.0 * f64::from(k), 0.0, 0.0);
                let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                sphere(&frame, Length::from_mm(1.0), &doc).unwrap().body
            };
            let settings = Settings::new();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            (1..n).fold(ball(0), |all, k| {
                boolean(&all, &ball(k), BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body
            })
        };
        for (b, faces, work) in [
            (post(70), 72, 2),
            (post(280), 282, 5),
            (balls(10), 10, 11),
            (balls(70), 70, 72),
        ] {
            assert_eq!(b.faces().count(), faces);
            let whole = against(&b, u64::MAX, &Stop::new());
            assert!(matches!(whole, (Ok(false), w) if w == work), "{whole:?}");
            let exact = against(&b, work, &Stop::new());
            assert!(matches!(exact, (Ok(false), w) if w == work), "{exact:?}");
            for limit in [0, 1, work - 1] {
                let short = against(&b, limit, &Stop::new());
                assert!(
                    matches!(short, (Err(BooleanError::Exhausted { .. }), w) if w == limit + 1),
                    "{short:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let stopped = against(&b, u64::MAX, &stop);
            assert!(
                matches!(stopped, (Err(BooleanError::Cancelled), 0)),
                "{stopped:?}"
            );
        }
    }

    /// A long run of edges from circle to circle is paid for by its ends and its corners.
    #[test]
    fn a_seam_in_many_parts_is_paid_for() {
        let v = VertexId::from_raw;
        let [low, high] = [0, 1].map(|k| Ends::from([(v(k), 2)]));
        for n in [100_u32, 400] {
            // 0, 2, 3 ... n + 1, 1
            let chain: Vec<u32> = [0].into_iter().chain(2..=n).chain([1]).collect();
            let seams: Vec<[VertexId; 2]> = chain.windows(2).map(|w| [v(w[0]), v(w[1])]).collect();
            let ask = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let found = seam_across(&seams, &low, &high, &mut budget, stop);
                (found, budget.used())
            };
            let work = u64::from(3 * n + 1);
            assert!(matches!(ask(work, &Stop::new()), (Ok(true), w) if w == work));
            let short = ask(work - 1, &Stop::new());
            assert!(
                matches!(short, (Err(BooleanError::Exhausted { .. }), _)),
                "{short:?}"
            );
            let stop = Stop::new();
            stop.set();
            let stopped = ask(work, &stop);
            assert!(
                matches!(stopped, (Err(BooleanError::Cancelled), 0)),
                "{stopped:?}"
            );
        }
    }
}
