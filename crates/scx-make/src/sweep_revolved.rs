// Written for solidcorex. Apache-2.0.
//! The whole-body sweep of a body of revolution (`CO25`, research 74 "CO25 as built").
//!
//! A body `T` whose every face is a surface of revolution about one line `B` (planes normal
//! to it, cylinders, cones and tori about it, spheres centred on it) is the revolve of its
//! meridian section. Two motions keep `B`'s direction and move it within the planes normal
//! to it: a turn about an axis `A` parallel to `B`, and a slide square to `B`. Under either,
//! with `P0` the plane through `B` square to the motion at the start (through `A` and `B`
//! for a turn, normal to the slide for a slide), the swept solid is
//!
//! ```text
//! S = H_back  ∪  Band  ∪  end(H_front)
//! ```
//!
//! - `T'` is `T` filled towards `B`: at each height along `B` the disc out to `T`'s farthest
//!   point. Its meridian section `M` (in `P0`, symmetric about `B`) is bounded by the right
//!   chain of `T`'s section (from its lowest to its highest point, a function of height) and
//!   that chain's mirror.
//! - `H_back` and `H_front` are the halves of `T'` behind and ahead of `P0`: the revolves of
//!   `M`'s right half about `B` over a half turn each.
//! - `Band` is `M` carried by the motion: its revolve about `A` over the turn, or its
//!   extrusion along the slide.
//! - `end` is the motion's end map.
//!
//! **Exact.** Every circle about `A` (every line along the slide) at a height meets `T'` in
//! one arc (segment) `[lo, hi]` that holds `P0`'s point, so the motion sweeps `[lo, hi + θ]`
//! of it: `H_back` holds `[lo, 0]`, `Band` `[0, θ]`, and `end(H_front)` `[θ, hi + θ]`. Where
//! `T` is not `T'` (a torus's hole), `T` meets that circle in `[lo, hi]` less gaps, each no
//! wider than the hole's reach `g` makes it (`2 asin(g / d)` about `A` at distance `d`, `2 g`
//! along a slide); when every gap is no wider than the motion, each gap point is reached
//! from the arc before it, so `T` sweeps what `T'` does. A turn shorter than a gap is
//! refused ([`SweepSolidUnsupported::Gap`]).
//!
//! **A slide shorter than a gap** (solidcore#36449, #36739: a ring moved less than its hole).
//! Where the gap `H` holds every point of `T'` nearer `B` than its wall, a disc at each
//! height, a point `q` of the filled sweep is missed when the whole segment `[q - v, q]` lies
//! in `H`; a disc is convex, so that is when both its ends do. So `S` is the filled sweep less
//! `H ∩ (H + v)`. Slid by exactly the least width of `H`, what is missed is two pits that touch
//! at a point, and so the solid there touches itself: it is built, with
//! [`WarningKind::Pinched`] on the vertex. A gap about the axis with material inside it (a ring
//! groove in a face), or under a lip of its wall, has no such rule and stays refused.
//!
//! The pieces' walls are revolves and an extrusion of `M`'s lines and arcs (planes,
//! cylinders, cones, spheres and tori), and they meet only along `M`'s boundary on `P0` and
//! on its copy at the end, so the walls alone are stitched into the solid: no caps, no
//! Boolean (the band's walls touch the halves' tangentially there, which the Boolean's
//! surface intersection cannot certify). A whole turn is the one revolve of `M` about `A`.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanError, BooleanOp, boolean_all, section};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId, FaceSide, PcurveWriteError};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionBooleanError, RegionOp, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};

use crate::error::{Defect, MakeError};
use crate::extrude::extrude_walls;
use crate::revolve::{Turn, revolve, revolve_sheet};
use crate::sweep_solid::{
    PARALLEL, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, face_region,
    moved,
};
use crate::sweep_turn::{arc_form, fraction, of_read, on_circle};

/// The line a body of revolution turns about: a point of it and its unit direction.
#[derive(Debug, Clone, Copy)]
struct Axis {
    at: Point3,
    dir: Vec3,
}

impl Axis {
    /// Whether the line through `p` along `d` is this one, to `zone`.
    fn holds(&self, p: Point3, d: Vec3, zone: f64) -> bool {
        d.cross(self.dir).length() <= PARALLEL && self.off(p) <= zone
    }

    /// The distance of `p` from the line.
    fn off(&self, p: Point3) -> f64 {
        (p - self.at).cross(self.dir).length()
    }
}

/// The axis `body` is a body of revolution about, or the first face that is not a surface of
/// revolution about the axis the faces before it gave. A body whose only curved faces are
/// spheres about one centre is one of revolution about every line through it: it takes the
/// one along `hint`. `Ok(None)` when no face fixes an axis (all planes).
fn axis_of(body: &Brep, hint: Vec3, zone: f64) -> Result<Option<Axis>, FaceId> {
    let mut axis: Option<Axis> = None;
    let mut centre: Option<Point3> = None;
    // Planes are checked once the axis is known.
    for face in body.faces() {
        let (at, dir) = match face.surface() {
            Surface::Plane(_) => continue,
            Surface::Cylinder(c) => (c.frame().origin(), c.frame().z().as_vec()),
            Surface::Cone(c) => (c.frame().origin(), c.frame().z().as_vec()),
            Surface::Torus(t) => (t.frame().origin(), t.frame().z().as_vec()),
            Surface::Sphere(s) => {
                let c = s.frame().origin();
                match &axis {
                    Some(a) if a.off(c) <= zone => continue,
                    Some(_) => return Err(face.id()),
                    // A sphere alone fixes no direction: take the next face's.
                    None => match centre {
                        Some(o) if (c - o).length() > zone => return Err(face.id()),
                        _ => {
                            centre = Some(c);
                            continue;
                        }
                    },
                }
            }
            _ => return Err(face.id()),
        };
        match &axis {
            None => axis = Some(Axis { at, dir }),
            Some(a) if a.holds(at, dir, zone) => {}
            Some(_) => return Err(face.id()),
        }
    }
    let axis = axis.or_else(|| centre.map(|at| Axis { at, dir: hint }));
    let Some(a) = axis else { return Ok(None) };
    for face in body.faces() {
        let fits = match face.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().cross(a.dir).length() <= PARALLEL,
            Surface::Sphere(s) => a.off(s.frame().origin()) <= zone,
            _ => true,
        };
        if !fits {
            return Err(face.id());
        }
    }
    Ok(Some(a))
}

/// Whether `body` is a body of revolution about one line ([`axis_of`] finds its axis), so a
/// turn takes this module's route rather than the face-by-face one (`sweep_turn_faces`).
pub(crate) fn of_revolution(body: &Brep, hint: Vec3, zone: f64) -> bool {
    matches!(axis_of(body, hint, zone), Ok(Some(_)))
}

/// Every face bounds material on exactly one side.
fn solid(body: &Brep) -> Result<(), SweepSolidError> {
    for face in body.faces() {
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        if front == back {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                face: face.id(),
            }));
        }
    }
    Ok(())
}

/// The filled meridian section of a body of revolution in the plane `P0`, read in `frame`
/// (`x` across `B` from it, `y` along `B`).
struct Hull {
    /// `M`: the right chain and its mirror.
    full: Region,
    /// `M`'s right half, `x >= 0`.
    half: Region,
    /// The farthest `x` of `M`.
    reach: f64,
    /// The farthest `x` of a gap (`M` less `T`'s section), 0 when there is none.
    gap: f64,
    /// The gaps.
    gaps: Vec<Region>,
    /// The right chain, from its lowest point to its highest, each piece rising.
    chain: Vec<Segment>,
}

/// `seg` split where its height (`y`) is least and greatest, each piece in order.
fn monotone(seg: &Segment, zone: f64) -> Result<Vec<Segment>, SweepSolidError> {
    let Some((c, rho, a0, sweep)) = arc_form(seg)? else {
        return Ok(vec![*seg]);
    };
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let mut fr: Vec<f64> = if matches!(seg, Segment::Circle { .. }) {
        // A whole circle starts at the bottom and is cut at the top.
        return Ok(vec![
            Segment::arc(
                c,
                on_circle(c, rho, -FRAC_PI_2),
                on_circle(c, rho, FRAC_PI_2),
                sense,
            ),
            Segment::arc(
                c,
                on_circle(c, rho, FRAC_PI_2),
                on_circle(c, rho, -FRAC_PI_2),
                sense,
            ),
        ]);
    } else {
        [FRAC_PI_2, -FRAC_PI_2]
            .into_iter()
            .filter_map(|b| fraction(a0, sweep, b))
            .filter(|f| f * sweep.abs() * rho > zone && (1.0 - f) * sweep.abs() * rho > zone)
            .collect()
    };
    fr.sort_by(f64::total_cmp);
    let mut pts = vec![seg.start()];
    pts.extend(fr.iter().map(|f| on_circle(c, rho, a0 + sweep * f)));
    pts.push(seg.end());
    Ok(pts
        .windows(2)
        .filter_map(|w| match *w {
            [p, q] => Some(Segment::arc(c, p, q, sense)),
            _ => None,
        })
        .collect())
}

/// The least and greatest `x` over `seg`.
fn x_span(seg: &Segment) -> Result<[f64; 2], SweepSolidError> {
    let whole = matches!(seg, Segment::Circle { .. });
    let (s, e) = (seg.start().x, seg.end().x);
    let mut span = if whole {
        [f64::INFINITY, f64::NEG_INFINITY]
    } else {
        [s.min(e), s.max(e)]
    };
    if let Some((c, rho, a0, sweep)) = arc_form(seg)? {
        for b in [0.0, PI] {
            if whole || fraction(a0, sweep, b).is_some() {
                let x = c.x + rho * fmath::cos(b);
                span = [span[0].min(x), span[1].max(x)];
            }
        }
    }
    Ok(span)
}

/// The greatest `|x|` over `seg`.
fn x_reach(seg: &Segment) -> Result<f64, SweepSolidError> {
    let [lo, hi] = x_span(seg)?;
    Ok(lo.abs().max(hi.abs()))
}

/// `seg` mirrored across `x = 0` (`flip_x`) and/or `y = 0` (`flip_y`), then moved by `dx`.
fn mapped(seg: &Segment, flip_x: bool, flip_y: bool, dx: f64) -> Result<Segment, SweepSolidError> {
    let sx = if flip_x { -1.0 } else { 1.0 };
    let sy = if flip_y { -1.0 } else { 1.0 };
    // One mirror reverses the turning sense; two keep it.
    remapped(
        seg,
        |p| Point2::new(sx * p.x + dx, sy * p.y),
        flip_x != flip_y,
    )
}

/// `seg` with every point within `zone` of the axis `x = 0` put on it, so a chain that
/// starts or ends on the axis meets its mirror exactly.
fn snapped(seg: &Segment, zone: f64) -> Result<Segment, SweepSolidError> {
    let on = |p: Point2| {
        if p.x.abs() <= zone {
            Point2::new(0.0, p.y)
        } else {
            p
        }
    };
    remapped(seg, on, false)
}

/// `seg` with its points mapped by `m`, its turning sense reversed when `mirror`.
fn remapped(
    seg: &Segment,
    m: impl Fn(Point2) -> Point2,
    mirror: bool,
) -> Result<Segment, SweepSolidError> {
    let flip = |s: Sense| match (mirror, s) {
        (false, s) => s,
        (true, Sense::Forward) => Sense::Reversed,
        (true, Sense::Reversed) => Sense::Forward,
    };
    Ok(match *seg {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), flip(sense)),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            // the seam carried by the map (a mirror turns it), a unit step from the centre
            let seam =
                (m(centre + *seam) - m(centre))
                    .normalized()
                    .ok_or(SweepSolidError::Defect {
                        why: "a circle's seam mapped to its centre",
                    })?;
            Segment::circle_from(m(centre), radius, seam, flip(sense))
        }
        _ => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Segment { kind: seg.kind() },
            ));
        }
    })
}

/// `body`'s section by the plane of `frame`, read in `frame`. The section's faces may be
/// split where the body's faces are (a seam in the plane): their union is the section.
fn cut_regions(
    body: &Brep,
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<Vec<Region>, SweepSolidError> {
    let res = cx.doc.resolution();
    let cut = section(body, &Surface::Plane(Plane::new(*frame)), cx)?;
    let mut faces = Vec::new();
    for face in cut.body.faces() {
        faces.push(face_region(face, frame, res)?);
    }
    // The first plane Boolean of these regions: a cubic among them is the body's, and not taken.
    combined(&faces, &[], RegionOp::Union, SweepSolidError::Planar, cx)
}

/// The planar Boolean of `a` and `b`, its pieces' regions. Both are made from [`cut_regions`]'s,
/// which hold no cubic, so one here is a defect ([`of_read`]).
fn planar(
    a: &[Region],
    b: &[&Region],
    op: RegionOp,
    cx: &Cx<'_>,
) -> Result<Vec<Region>, SweepSolidError> {
    combined(a, b, op, of_read, cx)
}

/// The planar Boolean of `a` and `b`, its pieces' regions, its error told by `told`.
fn combined(
    a: &[Region],
    b: &[&Region],
    op: RegionOp,
    told: fn(RegionBooleanError) -> SweepSolidError,
    cx: &Cx<'_>,
) -> Result<Vec<Region>, SweepSolidError> {
    let mut budget = cx.budget();
    let refs: Vec<&Region> = a.iter().collect();
    crate::sweep_turn::unpinched(
        scx_planar::boolean(&refs, b, op, cx.doc.resolution(), &mut budget, cx.stop)
            .map_err(told)?,
    )
}

/// The hull of `body`'s section by the plane of `frame` (`x` across `B`, `y` along it).
fn hull(body: &Brep, frame: &Frame, cx: &mut Cx<'_>) -> Result<Hull, SweepSolidError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let unsupported = || SweepSolidError::Unsupported(SweepSolidUnsupported::Profile);
    let regions = cut_regions(body, frame, cx)?;
    let mut budget = cx.budget();
    // A body of revolution's section is symmetric about `B`: one region across it, or a
    // region and its mirror that keep off it. The one reaching farthest across gives the
    // right chain.
    let mut best: Option<(f64, usize)> = None;
    for (i, r) in regions.iter().enumerate() {
        let mut hi = f64::NEG_INFINITY;
        for seg in r.outer().segments() {
            hi = hi.max(x_span(seg)?[1]);
        }
        if best.is_none_or(|(b, _)| hi > b) {
            best = Some((hi, i));
        }
    }
    let (_, chosen) = best.ok_or(SweepSolidError::Defect {
        why: "the body has no section through its axis",
    })?;
    let region = regions.get(chosen).ok_or_else(unsupported)?;
    let mut near = f64::INFINITY;
    for seg in region.outer().segments() {
        near = near.min(x_span(seg)?[0]);
    }
    if regions.len() > 2 || (regions.len() == 2 && near <= zone) {
        return Err(unsupported());
    }
    // The outer loop (counter-clockwise) cut into pieces monotone in height.
    let mut pieces: Vec<Segment> = Vec::new();
    for seg in region.outer().segments() {
        for piece in monotone(seg, zone)? {
            pieces.push(snapped(&piece, zone)?);
        }
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in &pieces {
        lo = lo.min(p.start().y);
        hi = hi.max(p.start().y);
    }
    // The rightmost lowest point starts the chain.
    let first = pieces
        .iter()
        .enumerate()
        .filter(|(_, p)| p.start().y <= lo + zone)
        .max_by(|(_, p), (_, q)| p.start().x.total_cmp(&q.start().x))
        .map(|(i, _)| i)
        .ok_or_else(unsupported)?;
    let mut chain: Vec<Segment> = Vec::new();
    let mut highest = f64::NEG_INFINITY;
    for &seg in pieces.iter().cycle().skip(first).take(pieces.len()) {
        if seg.start().y >= hi - zone {
            break;
        }
        // The chain must rise: it is then a function of height, every height meeting it once,
        // and (the loop running counter-clockwise) the section's farthest point there. It is
        // held to the highest point before it, not piece by piece: many short falls, each under
        // the zone, make a lip, and the slide of what is under it is not this route's (PF8290).
        // The zone is an allowance: the slot under a lip less deep than that is left open.
        highest = highest.max(seg.start().y);
        if seg.end().y < highest - zone || seg.start().x < -zone || seg.end().x < -zone {
            return Err(unsupported());
        }
        chain.push(seg);
    }
    let (Some(bottom), Some(top)) = (
        chain.first().map(Segment::start),
        chain.last().map(Segment::end),
    ) else {
        return Err(unsupported());
    };
    if top.y < hi - zone {
        return Err(unsupported());
    }
    // M: the chain up, across the top, its mirror down, across the bottom.
    let mut outer = chain.clone();
    if top.x > zone {
        outer.push(Segment::line(top, Point2::new(-top.x, top.y)));
    }
    for seg in chain.iter().rev() {
        outer.push(mapped(&seg.reversed(), true, false, 0.0)?);
    }
    if bottom.x > zone {
        outer.push(Segment::line(Point2::new(-bottom.x, bottom.y), bottom));
    }
    let full = Region::new(outer, Vec::new(), res).map_err(|_| unsupported())?;
    // The right half: the chain, the top to the axis, the axis down, the bottom back.
    let mut right = chain.clone();
    let on_axis = |y: f64| Point2::new(0.0, y);
    if top.x > zone {
        right.push(Segment::line(top, on_axis(top.y)));
    }
    right.push(Segment::line(on_axis(top.y), on_axis(bottom.y)));
    if bottom.x > zone {
        right.push(Segment::line(on_axis(bottom.y), bottom));
    }
    let half = Region::new(right, Vec::new(), res).map_err(|_| unsupported())?;
    let mut reach: f64 = 0.0;
    for seg in full.outer().segments() {
        reach = reach.max(x_reach(seg)?);
    }
    // The section must lie in M (a rising chain may still leave a piece of the loop past it,
    // an overhang), and the gaps are M less the section: a torus's hole, a well in the top.
    let refs: Vec<&Region> = regions.iter().collect();
    let outside = scx_planar::boolean(
        &refs,
        &[&full],
        RegionOp::Subtract,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(of_read)?;
    if !outside.is_empty() {
        return Err(unsupported());
    }
    let gaps = scx_planar::boolean(
        &[&full],
        &refs,
        RegionOp::Subtract,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(of_read)?;
    let mut gap: f64 = 0.0;
    for g in &gaps {
        for lp in core::iter::once(g.region.outer()).chain(g.region.holes()) {
            for seg in lp.segments() {
                gap = gap.max(x_reach(seg)?);
            }
        }
    }
    Ok(Hull {
        full,
        half,
        reach,
        gap,
        gaps: gaps.into_iter().map(|g| g.region).collect(),
        chain,
    })
}

/// The heights a gap's right half (`x >= 0` in `frame`, `y` along `B`) reaches from and to, where
/// it is a disc about `B` at every height between. `None` where that is not shown: the wall falls
/// somewhere, by more in all than a level shelf's heights can be rounded apart, or the axis does
/// not bound the gap all along.
///
/// A height is `(p - o) . y`, for the frame's origin `o` and direction `y`. Each term is rounded
/// by a few units in the last place of `p` and `o` times its component of `y`, and `y`'s own
/// rounding acts on the section alone. So a place far off across the axis lets nothing through.
/// Where the heights are so large that this passes a hundredth of the zone, a hundredth is all
/// that is let through.
fn disc_at_every_height(
    half: &Region,
    frame: &Frame,
    zone: f64,
) -> Result<Option<[f64; 2]>, SweepSolidError> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    // The height along the axis, and the wall counter-clockwise: rising or level throughout, so
    // each height meets it once. The falls are added up over the whole wall: many short ones,
    // each under the zone, make a lip with the hollow on both its sides.
    let (mut axis, mut falls, mut size) = (0.0, 0.0, 0.0_f64);
    for seg in half.outer().segments() {
        for piece in monotone(seg, 0.0)? {
            let (a, b) = (piece.start(), piece.end());
            lo = lo.min(a.y);
            hi = hi.max(a.y);
            size = size.max(a.x.abs()).max(a.y.abs());
            if a.x <= zone && b.x <= zone && matches!(piece, Segment::Line { .. }) {
                axis += a.y - b.y;
            } else {
                falls += (a.y - b.y).max(0.0);
            }
        }
    }
    let (o, y) = (frame.origin(), frame.y().as_vec());
    let along = (o.x * y.x).abs() + (o.y * y.y).abs() + (o.z * y.z).abs();
    let rounding = (64.0 * f64::EPSILON * (along + size)).min(zone / 100.0);
    let disc = falls <= rounding && (axis - (hi - lo)).abs() <= zone;
    Ok(disc.then_some([lo, hi]))
}

/// The solid of revolution about `B` of one of `hull`'s gaps ([`Hull::gaps`]), run on past
/// `T'` where the gap opens in its end plane, so cutting it out leaves no face on that plane.
/// `None` when the gap is not a disc about `B` at every height ([`disc_at_every_height`]).
fn hollow(
    gap: &Region,
    hull: &Hull,
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, SweepSolidError> {
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let (Some(bottom), Some(top)) = (
        hull.chain.first().map(|s| s.start().y),
        hull.chain.last().map(|s| s.end().y),
    ) else {
        return Ok(None);
    };
    let past = hull.reach;
    let right = rect([0.0, 2.0 * past], [bottom - past, top + past], res)?;
    let halves = planar(
        core::slice::from_ref(gap),
        &[&right],
        RegionOp::Intersect,
        cx,
    )?;
    let [half] = halves.as_slice() else {
        return Ok(None);
    };
    if !half.holes().is_empty() {
        return Ok(None);
    }
    let Some([lo, hi]) = disc_at_every_height(half, frame, zone)? else {
        return Ok(None);
    };
    let mut parts = vec![half.clone()];
    for (end, open, y) in [
        (top, hi >= top - zone, [top, top + past]),
        (bottom, lo <= bottom + zone, [bottom - past, bottom]),
    ] {
        let mut wide: f64 = 0.0;
        for p in half.outer().segments().iter().map(Segment::start) {
            if (p.y - end).abs() <= zone {
                wide = wide.max(p.x);
            }
        }
        if open && wide > zone {
            parts.push(rect([0.0, wide], y, res)?);
        }
    }
    let joined = planar(&parts, &[], RegionOp::Union, cx)?;
    let [region] = joined.as_slice() else {
        return Ok(None);
    };
    Ok(Some(revolve(region, frame, Turn::Full, cx)?.body))
}

/// `region` with every segment mapped by [`mapped`].
fn region_mapped(
    region: &Region,
    flip_y: bool,
    dx: f64,
    res: Resolution,
) -> Result<Region, SweepSolidError> {
    let segs = region
        .outer()
        .segments()
        .iter()
        .map(|s| mapped(s, false, flip_y, dx))
        .collect::<Result<Vec<_>, _>>()?;
    Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))
}

/// The walls of the halves `H_back` and `H_front` of `T'` about `frame`'s y axis, as sheets.
fn halves(hull: &Hull, frame: &Frame, cx: &mut Cx<'_>) -> Result<[Brep; 2], SweepSolidError> {
    let back = revolve_sheet(&hull.half, frame, Turn::Partial { from: -PI, to: 0.0 }, cx)?;
    let front = revolve_sheet(&hull.half, frame, Turn::Partial { from: 0.0, to: PI }, cx)?;
    Ok([back.body, front.body])
}

/// The three sheets stitched into the swept solid. They meet only along `M`'s boundary in
/// the start plane and its copy at the end (the caller has checked the end's half keeps off
/// the start's), so the stitch joins each edge to exactly one partner and closes the body;
/// no Boolean is needed, and none could be used: the band's walls touch the halves' walls
/// tangentially along those edges.
fn stitched(sheets: &[Brep; 3], cx: &mut Cx<'_>) -> Result<Swept, SweepSolidError> {
    let [back, band, front] = sheets;
    let done = stitch(&[back, band, front], Want::Solid, cx).map_err(SweepSolidError::Join)?;
    Ok(Swept {
        body: done.done.body,
        route: Route::Revolved,
        pieces: 3,
        warnings: Vec::new(),
    })
}

/// What [`turn`] makes of a body: the swept solid, or this route's verdict, reached before
/// anything is built, that the body's section is not one it sweeps.
#[derive(Debug)]
pub(crate) enum Revolved {
    Swept(Swept),
    /// About a parallel axis: the meridian section is no rising chain
    /// ([`SweepSolidUnsupported::Profile`]), its hole is wider than the turn carries it
    /// ([`SweepSolidUnsupported::Gap`]), or the end's half reaches round to the start's
    /// ([`SweepSolidUnsupported::Wrap`]). Read from the body's section alone; the caller
    /// routes the body by it (`sweep_turn`: the pin's face-by-face route where that builds
    /// it, else this refusal).
    Declined(SweepSolidUnsupported),
}

/// [`sweep_turn`](crate::sweep_turn) for a body the slab route does not take (`misfit` is
/// its first face that is no plane parallel or normal to the axis and no cylinder parallel
/// to it): built here when the body is one of revolution about a line parallel to the axis,
/// else refused as [`SweepSolidUnsupported::Turned`] at `misfit`. `k` is the unit axis and
/// `angle` positive. About a parallel axis, a section this route does not sweep is
/// [`Revolved::Declined`], decided before any piece is built.
pub(crate) fn turn(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Revolved, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let turned = SweepSolidError::Unsupported(SweepSolidUnsupported::Turned { face: misfit });
    let b = match axis_of(body, k, zone) {
        Ok(Some(b)) if b.dir.cross(k).length() <= PARALLEL => b,
        Ok(Some(b)) => {
            return meeting(body, origin, k, b, angle, cx)?
                .map(Revolved::Swept)
                .ok_or(turned);
        }
        Ok(None) => return Err(turned),
        Err(face) => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Turned { face },
            ));
        }
    };
    solid(body)?;
    // `B`'s foot on the axis and the direction from the axis to `B`.
    let rel = b.at - origin;
    let foot = origin + k * rel.dot(k);
    let to_b = b.at - foot;
    let d = to_b.length();
    let e = to_b.normalized().ok_or(SweepSolidError::Unsupported(
        SweepSolidUnsupported::AcrossAxis,
    ))?;
    let e = e.as_vec();
    let frame_b = Frame::new(b.at, e.cross(k), e).ok_or(SweepSolidError::Defect {
        why: "the section plane has no frame",
    })?;
    let hull = match hull(body, &frame_b, cx) {
        Ok(hull) => hull,
        // The section's shape, read before anything is built (no build has failed).
        Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Profile)) => {
            return Ok(Revolved::Declined(SweepSolidUnsupported::Profile));
        }
        Err(e) => return Err(e),
    };
    if hull.reach >= d - zone {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::AcrossAxis,
        ));
    }
    if angle * (d + hull.reach) <= zone {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::Turn {
            origin: [origin.x, origin.y, origin.z],
            axis: [k.x, k.y, k.z],
            angle,
        }));
    }
    let whole = (TAU - angle) * (d + hull.reach) <= zone;
    // A gap of half-width `g` about `B` spans at most `2 asin(g / d)` about the axis.
    if !whole && hull.gap > 0.0 && 2.0 * fmath::asin(hull.gap / d) > angle {
        return Ok(Revolved::Declined(SweepSolidUnsupported::Gap));
    }
    let frame_a = Frame::new(foot, e.cross(k), e).ok_or(SweepSolidError::Defect {
        why: "the axis plane has no frame",
    })?;
    let band_region = region_mapped(&hull.full, false, d, doc.resolution())?;
    if whole {
        let band = revolve(&band_region, &frame_a, Turn::Full, cx)?;
        return Ok(Revolved::Swept(Swept {
            body: band.body,
            route: Route::Revolved,
            pieces: 1,
            warnings: Vec::new(),
        }));
    }
    // The halves reach `asin(reach / d)` about the axis either side of their planes: the
    // end's must keep off the start's.
    if angle + 2.0 * fmath::asin(hull.reach / d) + zone / d >= TAU {
        return Ok(Revolved::Declined(SweepSolidUnsupported::Wrap));
    }
    let band = revolve_sheet(
        &band_region,
        &frame_a,
        Turn::Partial {
            from: 0.0,
            to: angle,
        },
        cx,
    )?;
    let [back, front] = halves(&hull, &frame_b, cx)?;
    let end = Affine::rotation(origin, k, angle).map_err(|_| SweepSolidError::Defect {
        why: "the turn has no map",
    })?;
    let front = moved(&front, &end, doc)?;
    stitched(&[back, band.body, front], cx).map(Revolved::Swept)
}

/// `region` with every segment's points mapped by `m` (`mirror` when `m` reverses the turning
/// sense); the loops' orientation is restored by [`Region::new`].
fn region_by(
    region: &Region,
    m: impl Fn(Point2) -> Point2 + Copy,
    mirror: bool,
    res: Resolution,
) -> Result<Region, SweepSolidError> {
    let lp = |l: &scx_planar::Loop| -> Result<Vec<Segment>, SweepSolidError> {
        l.segments()
            .iter()
            .map(|s| remapped(s, m, mirror))
            .collect()
    };
    let holes = region.holes().iter().map(lp).collect::<Result<_, _>>()?;
    Region::new(lp(region.outer())?, holes, res).map_err(|e| SweepSolidError::Make(e.into()))
}

/// The rectangle `[x0, x1] × [y0, y1]`.
fn rect(x: [f64; 2], y: [f64; 2], res: Resolution) -> Result<Region, SweepSolidError> {
    let c = [
        Point2::new(x[0], y[0]),
        Point2::new(x[1], y[0]),
        Point2::new(x[1], y[1]),
        Point2::new(x[0], y[1]),
    ];
    let segs = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))
}

/// The greatest angle from the `+y` pole over `seg` (a segment in the quarter `x, y >= 0`):
/// exact for lines and arcs about the origin (the angle runs monotone along them), a bound
/// for other arcs (the angle the whole circle subtends).
fn from_pole(seg: &Segment, zone: f64) -> Result<f64, SweepSolidError> {
    let at = |p: Point2| fmath::atan2(p.x, p.y);
    let mut hi = at(seg.start()).max(at(seg.end()));
    if let Some((c, rho, _, _)) = arc_form(seg)? {
        let off = fmath::hypot(c.x, c.y);
        if off > zone {
            hi = if rho >= off {
                PI
            } else {
                hi.max(at(c) + fmath::asin(rho / off))
            };
        }
    }
    Ok(hi)
}

/// The greatest angle from the `+y` pole over `regions`' boundaries; 0 for none.
fn regions_from_pole(regions: &[Region], zone: f64) -> Result<f64, SweepSolidError> {
    let mut hi: f64 = 0.0;
    for r in regions {
        for lp in core::iter::once(r.outer()).chain(r.holes()) {
            for seg in lp.segments() {
                hi = hi.max(from_pole(seg, zone)?);
            }
        }
    }
    Ok(hi)
}

/// The turn of a body of revolution about a line `B` that meets the axis `A` at a point `O`,
/// at an angle to it (`BB2`, research 88 "BB2 as built").
///
/// Every circle about `A` lies on a sphere about `O`, which meets `T` in zones about `B`.
/// `T'+` fills the part of `T` on `B`'s `+b` side of `O` towards the pole `+b` (on each
/// sphere the cap out to that part's farthest point), `T'-` the part on the `-b` side
/// towards `-b`. A cap meets each circle about `A` in one arc, about the circle's point
/// nearest the pole: for `T'+` its point in the half-plane `phi = 0` of `P0` (through `A`
/// and `B`, on `+b`'s side of `A`), for `T'-` its point at `phi = pi`. Each `T'±` is then
/// swept as the module docs' `T'` is, its halves the revolves about `B` of its quarter
/// section and its band the revolve about `A` of its section from its half-plane, and the
/// two united. Only lines and arcs of the section are revolved: planes, cylinders, cones,
/// spheres and tori.
///
/// **Exact.** The fill `T'± \ T` lies within `delta` of its pole; on a circle about `A` the
/// cap of radius `delta` spans at most `2 asin(sin delta / sin gamma)` (`gamma` the angle
/// between `A` and `B`) and the arc's ends are in `T`, so a turn at least that wide reaches
/// every fill point from `T` ([`SweepSolidUnsupported::Gap`] otherwise). A cap holding a
/// whole circle about `A` (its radius past `gamma`) is refused ([`SweepSolidUnsupported::Wrap`]),
/// as is a turn whose end halves reach round to the start's.
fn meeting(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    b: Axis,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Swept>, SweepSolidError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let profile = || SweepSolidError::Unsupported(SweepSolidUnsupported::Profile);
    let wrap = || SweepSolidError::Unsupported(SweepSolidUnsupported::Wrap);
    // The nearest points of `A` and `B`: they must meet.
    let (kb, w) = (k.dot(b.dir), origin - b.at);
    let across = 1.0 - kb * kb;
    let (kw, bw) = (k.dot(w), b.dir.dot(w));
    let o = origin + k * ((kb * bw - kw) / across);
    let on_b = b.at + b.dir * ((bw - kb * kw) / across);
    if (o - on_b).length() > zone || angle >= TAU {
        return Ok(None);
    }
    // At a slant, a body holding `O` holds whole circles about `A` in its caps (below). One
    // whose vertices lie on both sides of `O` along `B` is refused before its section, the
    // costly part, is taken: the route builds no such body yet.
    if kb.abs() > PARALLEL {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for v in body.vertices() {
            let t = (v.point() - o).dot(b.dir);
            (lo, hi) = (lo.min(t), hi.max(t));
        }
        if lo < -zone && hi > zone {
            return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Wrap));
        }
    }
    solid(body)?;
    let sin_g = across.sqrt();
    // The least angle between the lines `A` and `B`.
    let least = fmath::acos(kb.abs());
    let defect = |why| SweepSolidError::Defect { why };
    let u = (b.dir - k * kb)
        .normalized()
        .ok_or_else(|| defect("the axes are parallel"))?
        .as_vec();
    let zn = u.cross(k);
    let frame =
        Frame::new(o, zn, b.dir.cross(zn)).ok_or_else(|| defect("the axis plane has no frame"))?;
    let cut = cut_regions(body, &frame, cx)?;
    let mut big: f64 = 0.0;
    for r in &cut {
        for seg in r.outer().segments() {
            let [lo, hi] = x_span(seg)?;
            let mut far = lo.abs().max(hi.abs());
            for p in [seg.start(), seg.end()] {
                far = far.max(p.y.abs());
            }
            if let Some((c, rho, _, _)) = arc_form(seg)? {
                far = far.max(c.y.abs() + rho);
            }
            big = big.max(far);
        }
    }
    let big = 2.0 * big + 1.0;
    let eps = zone / big;
    let quarter = rect([0.0, big], [0.0, big], res)?;
    let end = Affine::rotation(origin, k, angle).map_err(|_| defect("the turn has no map"))?;
    let mut swept: Vec<Brep> = Vec::new();
    for s in [1.0, -1.0] {
        // In the `-b` frame (`y` along `-b`, the same `x`) the section is mirrored in `y`.
        let regions = if s > 0.0 {
            cut.clone()
        } else {
            cut.iter()
                .map(|r| region_by(r, |p| Point2::new(p.x, -p.y), true, res))
                .collect::<Result<_, _>>()?
        };
        let part = planar(&regions, &[&quarter], RegionOp::Intersect, cx)?;
        if part.is_empty() {
            continue;
        }
        // The cap holds at least the part: a part reaching past `gamma` holds a whole circle.
        if regions_from_pole(&part, zone)? > least + eps {
            return Err(wrap());
        }
        // The quarter section of `T'`: the part turned a quarter turn towards the pole.
        let filled = planar(
            &crate::sweep_turn::turned(&part, FRAC_PI_2, res, cx)?,
            &[&quarter],
            RegionOp::Intersect,
            cx,
        )?;
        let [q] = filled.as_slice() else {
            return Err(profile());
        };
        let refs: Vec<&Region> = part.iter().collect();
        let fill = planar(core::slice::from_ref(q), &refs, RegionOp::Subtract, cx)?;
        // The halves meet the band only on its ends, and the end's half keeps off the start's,
        // when no circle about `A` lies whole in the cap and the arcs' reach about `A`
        // (`asin(sin cap / sin gamma)` each side) and the turn fall short of a whole turn. A
        // whole circle would need the pieces united, and the band's revolve then has its
        // apex on the halves' walls where they cross `A`, which the Boolean cannot resolve.
        let cap = regions_from_pole(core::slice::from_ref(q), zone)?;
        let half = fmath::asin((fmath::sin(cap.min(least)) / sin_g).min(1.0));
        if cap > least + eps || angle + 2.0 * half + eps >= TAU {
            return Err(wrap());
        }
        if !fill.is_empty() {
            let delta = regions_from_pole(&fill, zone)?;
            if delta >= least - eps
                || 2.0 * fmath::asin((fmath::sin(delta) / sin_g).min(1.0)) > angle
            {
                return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Gap));
            }
        }
        let (pole, us) = (b.dir * s, u * s);
        let zs = us.cross(k);
        let frame_b = Frame::new(o, zs, pole.cross(zs))
            .ok_or_else(|| defect("the axis plane has no frame"))?;
        let frame_a = Frame::new(o, zs, us).ok_or_else(|| defect("the axis plane has no frame"))?;
        // `T'`'s whole section across `B`, read in `frame_a` (`x` from `A` along `us`, `y`
        // along `A`): the same plane and normal, turned within it.
        let mirror = region_by(q, |p| Point2::new(-p.x, p.y), true, res)?;
        let whole = planar(core::slice::from_ref(q), &[&mirror], RegionOp::Union, cx)?;
        let xb = frame_b.x().as_vec();
        let (cx_, cy_) = ((xb.dot(us), xb.dot(k)), (pole.dot(us), pole.dot(k)));
        let turn =
            move |p: Point2| Point2::new(p.x * cx_.0 + p.y * cy_.0, p.x * cx_.1 + p.y * cy_.1);
        let whole = whole
            .iter()
            .map(|r| region_by(r, turn, false, res))
            .collect::<Result<Vec<_>, _>>()?;
        let side = rect([0.0, big], [-big, big], res)?;
        let band = planar(&whole, &[&side], RegionOp::Intersect, cx)?;
        let [band] = band.as_slice() else {
            return Err(profile());
        };
        let back = Turn::Partial { from: -PI, to: 0.0 };
        let front = Turn::Partial { from: 0.0, to: PI };
        let along = Turn::Partial {
            from: 0.0,
            to: angle,
        };
        let back = revolve_sheet(q, &frame_b, back, cx)?.body;
        let front = moved(&revolve_sheet(q, &frame_b, front, cx)?.body, &end, doc)?;
        let band = revolve_sheet(band, &frame_a, along, cx)?.body;
        swept.push(stitched(&[back, band, front], cx)?.body);
    }
    let (body, warnings) = match swept.as_slice() {
        [one] => (one.clone(), Vec::new()),
        [a, b] => {
            let done = boolean_all(a, &[b], BooleanOp::Union, cx)?;
            (done.body, done.report.warnings)
        }
        _ => return Err(defect("the body has no section through the axes' plane")),
    };
    Ok(Some(Swept {
        body,
        route: Route::Revolved,
        pieces: 3 * swept.len(),
        warnings,
    }))
}

/// Whether `body` is one of revolution about a line square to the unit `dir`: the body
/// [`slide`] builds.
pub(crate) fn square_axis(body: &Brep, dir: Vec3, zone: f64) -> bool {
    matches!(axis_of(body, Vec3::Z, zone), Ok(Some(b)) if b.dir.dot(dir).abs() <= PARALLEL)
}

/// [`sweep_solid`](crate::sweep_solid)'s slide by `v` (unit `dir`) for a body with a torus
/// face (`torus`, the first): built here when the body is one of revolution about a line
/// square to the slide, else refused as [`SweepSolidUnsupported::TorusSlide`].
pub(crate) fn slide(
    body: &Brep,
    v: Vec3,
    dir: Vec3,
    torus: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let refused = SweepSolidError::Unsupported(SweepSolidUnsupported::TorusSlide { face: torus });
    let b = match axis_of(body, Vec3::Z, zone) {
        Ok(Some(b)) if b.dir.dot(dir).abs() <= PARALLEL => b,
        Ok(_) => return Err(refused),
        Err(face) => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Surface { face },
            ));
        }
    };
    solid(body)?;
    square(body, v, dir, &b, cx)
}

/// [`sweep_solid`](crate::sweep_solid)'s slide by `v` (unit `dir`) of a body whose curved
/// faces lie on more than one quadric: built here when it is a solid of revolution about a
/// line square to the slide (a turned part with cones and a bore, say), `None` otherwise
/// (the caller refuses it).
///
/// # Errors
///
/// As [`slide`]'s, [`SweepSolidUnsupported::Gap`] for a groove about the axis wider than the
/// slide among them.
pub(crate) fn across(
    body: &Brep,
    v: Vec3,
    dir: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Swept>, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let b = match axis_of(body, Vec3::Z, zone) {
        Ok(Some(b)) if b.dir.dot(dir).abs() <= PARALLEL => b,
        _ => return Ok(None),
    };
    if solid(body).is_err() {
        return Ok(None);
    }
    square(body, v, dir, &b, cx).map(Some)
}

/// The slide by `v` (unit `dir`) of a solid of revolution about `b`, square to it (the
/// module's slide).
fn square(
    body: &Brep,
    v: Vec3,
    dir: Vec3,
    b: &Axis,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    // x across `B` square to the slide, so the half turn from x to -x runs through `dir`.
    let e = dir.cross(b.dir);
    let frame_b = Frame::new(b.at, e.cross(b.dir), e).ok_or(SweepSolidError::Defect {
        why: "the section plane has no frame",
    })?;
    let hull = hull(body, &frame_b, cx)?;
    let len = v.length();
    let end = Affine::translation(v);
    // What the slide never reaches, a piece for each gap wider than it.
    let mut missed: Vec<Brep> = Vec::new();
    for gap in &hull.gaps {
        let mut reach: f64 = 0.0;
        for seg in gap.outer().segments() {
            reach = reach.max(x_reach(seg)?);
        }
        if 2.0 * reach <= len {
            continue;
        }
        let Some(hollow) = hollow(gap, &hull, &frame_b, cx)? else {
            return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Gap));
        };
        let on = moved(&hollow, &end, doc)?;
        missed.push(boolean_all(&hollow, &[&on], BooleanOp::Intersect, cx)?.body);
    }
    // The band: M extruded along the slide. In a frame whose z is the slide and x is `e`,
    // y is minus `B`'s direction.
    let frame_s = Frame::new(b.at, dir, e).ok_or(SweepSolidError::Defect {
        why: "the slide has no frame",
    })?;
    let band_region = region_mapped(&hull.full, true, 0.0, doc.resolution())?;
    let band = extrude_walls(&band_region, &frame_s, [0.0, len], cx)?;
    let [back, front] = halves(&hull, &frame_b, cx)?;
    let front = moved(&front, &end, doc)?;
    let filled = stitched(&[back, band, front], cx)?;
    if missed.is_empty() {
        return Ok(filled);
    }
    let missed: Vec<&Brep> = missed.iter().collect();
    // Two pits left either side of the narrowest height of a ring's hole touch where the slide
    // is as long as the hole is wide there: the solid is so, and said to be.
    let done = boolean_all(&filled.body, &missed, BooleanOp::Subtract, cx)?.say_pinched(&[]);
    Ok(Swept {
        body: done.body,
        warnings: done.report.warnings,
        ..filled
    })
}

/// [`sweep_solid`](crate::sweep_solid)'s slide by `v` (unit `dir`) along the axis of a body
/// of revolution that has a cone face, built here; `None` for any other body (the caller's
/// routes take it): one with no cone, not of revolution about a line along the slide, not
/// solid, with a gap (a hole about the axis), whose meridian has an arc, or whose right chain
/// does not rise to its farthest point and then fall back (a waist).
///
/// **Exact.** Every line along the slide is a line along `B`, so the swept solid is the
/// revolve of the half section swept along `B`: at height `h` it reaches
/// `max r(h - t), 0 <= t <= d`, `r` the chain's radius. With the chain rising in `r` to its
/// farthest point `p` and falling after it, that is the chain up to `p`, the segment from `p`
/// to `p + d`, and the rest of the chain carried by `d` (a downward slide carries the part up
/// to `p` instead). The section is written down from those pieces and revolved: no Boolean,
/// of solids or of regions. The union of the body and its moved copy, which this replaces,
/// meets two coaxial cones as near as the slide is short, which the Boolean cannot always
/// certify (research 74, the as-built note for task `MR1y`).
pub(crate) fn along(
    body: &Brep,
    v: Vec3,
    dir: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Swept>, SweepSolidError> {
    if !body
        .faces()
        .any(|f| matches!(f.surface(), Surface::Cone(_)))
    {
        return Ok(None);
    }
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let b = match axis_of(body, dir, zone) {
        Ok(Some(b)) if b.dir.cross(dir).length() <= PARALLEL => b,
        _ => return Ok(None),
    };
    if solid(body).is_err() {
        return Ok(None);
    }
    // x square to `B`, y along it.
    let x = b.dir.any_perp().as_vec();
    let frame = Frame::new(b.at, x.cross(b.dir), x).ok_or(SweepSolidError::Defect {
        why: "the section plane has no frame",
    })?;
    // A section the Boolean cannot cut leaves the body to the union. The one known is a cone
    // within about 1e-9 of a cylinder, whose apex is so far out that its pcurves do not close
    // (`imprint_loops`); the union builds it (74 "MR1y as built", Open).
    let hull = match hull(body, &frame, cx) {
        Ok(h) => h,
        Err(
            SweepSolidError::Unsupported(_)
            | SweepSolidError::Boolean(BooleanError::Defect(_) | BooleanError::Unsupported(_)),
        ) => return Ok(None),
        Err(e) => return Err(e),
    };
    if hull.gap > 0.0 {
        return Ok(None);
    }
    let mut ends: Vec<Point2> = Vec::with_capacity(hull.chain.len() + 1);
    for seg in &hull.chain {
        let &Segment::Line { start, end } = seg else {
            return Ok(None);
        };
        if ends.is_empty() {
            ends.push(start);
        }
        ends.push(end);
    }
    // The farthest point, and the chain rising to it and falling after it.
    let Some(peak) = ends
        .iter()
        .enumerate()
        .max_by(|(_, p), (_, q)| p.x.total_cmp(&q.x))
        .map(|(i, _)| i)
    else {
        return Ok(None);
    };
    let pairs = || ends.iter().zip(ends.iter().skip(1));
    let rises = pairs().take(peak).all(|(a, b)| b.x >= a.x);
    let falls = pairs().skip(peak).all(|(a, b)| b.x <= a.x);
    if !(rises && falls) {
        return Ok(None);
    }
    let d = v.dot(b.dir);
    let by = |p: Point2, k: f64| Point2::new(p.x, p.y + k);
    // Up to the peak carried by `low`, after it by `high`.
    let (low, high) = if d > 0.0 { (0.0, d) } else { (d, 0.0) };
    let mut pts: Vec<Point2> = Vec::with_capacity(ends.len() + 3);
    for (i, &p) in ends.iter().enumerate() {
        match i.cmp(&peak) {
            core::cmp::Ordering::Less => pts.push(by(p, low)),
            core::cmp::Ordering::Equal => {
                pts.push(by(p, low));
                pts.push(by(p, high));
            }
            core::cmp::Ordering::Greater => pts.push(by(p, high)),
        }
    }
    // Across the top to the axis, down it, and back to the bottom.
    let (Some(&bottom), Some(&top)) = (pts.first(), pts.last()) else {
        return Ok(None);
    };
    let on_axis = |y: f64| Point2::new(0.0, y);
    if top.x > zone {
        pts.push(on_axis(top.y));
    }
    pts.push(on_axis(bottom.y));
    if bottom.x <= zone {
        pts.pop();
    }
    let mut segs: Vec<Segment> = pts
        .iter()
        .zip(pts.iter().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    if let (Some(&last), Some(&first)) = (pts.last(), pts.first()) {
        segs.push(Segment::line(last, first));
    }
    let section =
        Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))?;
    // A cone whose radii differ by a hair over the zone is one `revolve` cannot place a
    // circle's pcurve on (`pcurve_needs_fit`; radii 4 and 4 + 1e-5 in any frame): such a body
    // is left to the union, which builds it within the bound (74 "MR1y as built", Open).
    let made = match revolve(&section, &frame, Turn::Full, cx) {
        Ok(made) => made,
        Err(MakeError::Defect(Defect::Pcurve(PcurveWriteError::NeedsFit { .. }))) => {
            return Ok(None);
        }
        Err(e) => return Err(e.into()),
    };
    Ok(Some(Swept {
        body: made.body,
        route: Route::Revolved,
        pieces: 1,
        warnings: Vec::new(),
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// A cubic in a section cut through the axis is the body's: not supported. In a region made from
    /// such a section, which was read without one, it is a defect.
    #[test]
    fn a_cubic_is_a_limit_in_the_section_and_a_defect_after_it() {
        let doc = scx_brep::Document::default();
        let p = Point2::new;
        let sides = vec![
            Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
            Segment::cubic(p(4.0, 0.0), p(5.0, 1.0), p(5.0, 3.0), p(4.0, 4.0)),
            Segment::line(p(4.0, 4.0), p(0.0, 4.0)),
            Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
        ];
        let region = [Region::new(sides, Vec::new(), doc.resolution()).unwrap()];
        let mut plain = scx_brep::op::PlainCx::new();
        let cx = plain.cx(&doc);
        let first = combined(&region, &[], RegionOp::Union, SweepSolidError::Planar, &cx);
        let first = first.unwrap_err();
        assert_eq!(
            first,
            SweepSolidError::Planar(RegionBooleanError::GeneralCurve)
        );
        assert_eq!(first.kind(), scx_num::error::ErrorKind::Unsupported);
        let later = planar(&region, &[], RegionOp::Union, &cx).unwrap_err();
        assert_eq!(later.kind(), scx_num::error::ErrorKind::Defect, "{later:?}");
    }

    /// A hollow of radius 1 to half its height and 4 above is a disc at every height where the
    /// step is level, and is not where it falls by 2^-14, by less than the zone, or by a fiftieth
    /// of it. Where the drum stands does not matter: at the origin, 2^27 off across the axis, 2^40
    /// off along it (there a fall of a fiftieth of the zone is less than the heights' rounding),
    /// or leaning.
    #[test]
    fn a_falling_step_is_no_disc_wherever_the_body_stands() {
        let res = scx_brep::Document::default().resolution();
        let zone = res.zone().mm();
        let across = 134_217_728.0;
        let up = across * 8192.0;
        let upright = |o: [f64; 3]| Frame::new(Point3::from_array(o), -Vec3::Y, Vec3::X).unwrap();
        let leaning = Frame::new(
            Point3::new(70.0, -30.0, 20.0),
            Vec3::new(0.0, -0.8, 0.6),
            Vec3::X,
        )
        .unwrap();
        for frame in [
            upright([0.0; 3]),
            upright([across, 0.0, 0.0]),
            upright([0.0, 0.0, up]),
            leaning,
        ] {
            for fall in [0.0, 1.0 / 16_384.0, zone / 2.0, zone / 50.0] {
                let corners = [
                    (0.0, 0.0),
                    (1.0, 0.0),
                    (1.0, 1.0),
                    (1.125, 1.0 - fall),
                    (4.0, 1.0 - fall),
                    (4.0, 2.0),
                    (0.0, 2.0),
                ]
                .map(|(x, y)| Point2::new(x, y));
                let next = corners.iter().cycle().skip(1);
                let sides = corners.iter().zip(next);
                let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
                let half = Region::new(sides, Vec::new(), res).unwrap();
                let got = disc_at_every_height(&half, &frame, zone).unwrap();
                let want = (fall == 0.0).then_some([0.0, 2.0]);
                assert_eq!(got, want, "{fall} at {:?}", frame.origin());
            }
        }
    }

    /// PF1260: a hull segment the turned route does not read is refused naming its kind, not
    /// as a defect.
    #[test]
    fn remapped_refuses_a_kind_it_does_not_read_by_name() {
        let p = Point2::new;
        let cubic = Segment::cubic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), p(-1.0, 0.0));
        assert_eq!(
            remapped(&cubic, |q| q, true),
            Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Segment {
                    kind: scx_planar::SegmentKind::Cubic
                }
            ))
        );
    }
}
