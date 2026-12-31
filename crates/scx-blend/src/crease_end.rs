// Written for solidcorex. Apache-2.0.
//! A round ended on a curved end face's surface continued (rows PF1997, PF2014): the pin's
//! `cut_fillet_at_open_end` with a `continued_surface` (`fillet_cliff_overflow.rs`), here for
//! [`crate::crease`]'s regions.
//!
//! **The pin's method**: the end face's surface, continued as itself past the fillet (a
//! cylinder, cone, sphere or torus; any other non-planar face is refused), sections each
//! fillet face; the section nearest the end vertex splits it, and the piece beyond the end
//! (the one not holding the edge's middle) is deleted.
//!
//! **Here** the round's region (the material between the round and its edge) is cut by the
//! solid the end face's surface bounds ([`EndSolid`]): less that solid where the edge runs
//! outside it (the body past the end face is the solid, as at a boss), or kept inside it where
//! the edge runs inside (the body past the end face is outside, as at a bore). The region's
//! end plane square to the edge ([`EndWall::cut`]) is placed so that the surface, not the
//! plane, ends every line of the region along the edge:
//! - **outside** (less the solid): each such line meets the solid in one interval, the solid
//!   being convex; the plane lies inside every interval (past the latest exit and before the
//!   earliest entry), so the region keeps exactly its part before the surface, and nothing of
//!   the solid lies between the surface and the edge (the piece the pin keeps).
//! - **inside** (kept in the solid): the plane lies past the farthest point of the solid any
//!   such line can reach ([`EndSolid::reach`]); a line leaves a convex solid once, so nothing
//!   is kept past the surface. The region's other end must lie inside the solid too
//!   ([`EndWall::holds`]), else the solid would cut the round there as well.
//!
//! Each line's interval is a quadratic's (exact for these surfaces). The region's lines run
//! through the section's convex hull ([`EndWall::cut`]'s `hull`); over a convex hull the
//! entry depth is concave and the exit depth convex in the line's foot (the solid is convex),
//! so the hull's corners bound both: the plane found from the corners holds for every line.
//!
//! Taken: a cylinder, a cone (one nappe, its solid up to the apex), a sphere and a torus
//! (row PF2014, slice 2). A torus's tube is not convex (a line can meet it twice), but away
//! from its axis by at least its core radius `R` it is the convex hull of the tube
//! ([`EndSolid::Torus`]): the disc of the tube's section and that hull's agree where the
//! distance from the axis is `R` or more. So a torus end is taken where the end vertex lies
//! on the tube's outer half and the whole region does too ([`EndWall::holds`]): over the
//! region the tube is that convex hull, and every rule above holds with it. An end on the
//! tube's inner half (where the tube is saddle shaped) is `None`, as is a NURBS face, which
//! does not continue as itself in the pin either: the end stays crowded.

use core::f64::consts::{PI, TAU};

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_make::MakeError;
use scx_make::Turn;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

use crate::crease::unit;
use crate::flat::{cross, dot};

mod band;
pub(crate) use band::Band;

/// How far past the region along its axis a cylinder's or a cone's solid runs at each end,
/// so that its caps stand clear of the region (the unit [`crate::crease`]'s end walls took
/// before PF2014).
const PAST: f64 = 1.0;

/// The solid one of a curved end face's surfaces bounds, continued as itself.
#[derive(Clone, Copy, Debug, PartialEq)]
#[allow(clippy::large_enum_variant)] // a plain `Copy` value carried in each `Cut`; a band holds its section inline
pub(crate) enum EndSolid {
    /// The solid cylinder about the axis through `foot` along the unit `axis`.
    Cylinder {
        foot: Point3,
        axis: Vec3,
        radius: f64,
    },
    /// The solid cone from `apex` along the unit `axis` (its nappe holding the face), its
    /// radius `slope` times the length along the axis.
    Cone {
        apex: Point3,
        axis: Vec3,
        slope: f64,
    },
    /// The solid ball.
    Sphere { centre: Point3, radius: f64 },
    /// The convex hull of the solid torus about the axis through `centre` along the unit
    /// `axis`, its core circle of radius `major` (above `minor`) in the plane through `centre`
    /// square to the axis, its tube of radius `minor`: the points within `minor` of the core
    /// plane and within `major + sqrt(minor^2 - z^2)` of the axis at height `z`. It is the
    /// solid tube where the distance from the axis is `major` or more, and the only part read
    /// is there ([`EndWall::holds`]).
    Torus {
        centre: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
    /// The convex hull of the solid cylinder about the axis through `foot` along the unit
    /// `axis` and the plane face tangent to it that it runs on into along the unit `toward`
    /// (square to the axis, row PF5188: a round's cylinder ending on the flat top it was rolled
    /// off): the slab within `radius` of the plane through the axis along `toward`, on
    /// `toward`'s side of the axis, and the solid cylinder's half on the other side. In the
    /// plane square to the axis it is a half disc and the strip running on from it.
    Slab {
        foot: Point3,
        axis: Vec3,
        radius: f64,
        toward: Vec3,
    },
    /// The solid under a band of one section carried along a line, tangent along a line to
    /// the plane face it was rolled off (row PF5189, [`Band`]): a curvature-continuous round's
    /// band and its flat top, as [`EndSolid::Slab`] is a circular round's.
    Band(Band),
}

impl EndSolid {
    /// The solid `s` bounds, for the kinds the module takes.
    pub(crate) fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Cylinder(c) => Some(Self::Cylinder {
                foot: c.frame().origin(),
                axis: c.frame().z().into(),
                radius: c.radius().mm(),
            }),
            Surface::Cone(c) => {
                let (apex, axis, slope) = crate::crease::apex_axis(c)?;
                Some(Self::Cone { apex, axis, slope })
            }
            Surface::Sphere(s) => Some(Self::Sphere {
                centre: s.frame().origin(),
                radius: s.radius().mm(),
            }),
            Surface::Torus(t) => {
                let (major, minor) = (t.major().mm(), t.minor().mm());
                (minor < major).then(|| Self::Torus {
                    centre: t.frame().origin(),
                    axis: t.frame().z().into(),
                    major,
                    minor,
                })
            }
            _ => None,
        }
    }

    /// The interval of `t` where `o + t d` lies inside the solid (an end may be infinite for
    /// a cone): the quadratic `A t^2 + B t + C <= 0` of the surface's implicit form, on the
    /// cone's own nappe. `None` where the line misses the solid or only touches it.
    pub(crate) fn chord(&self, o: Point3, d: Vec3) -> Option<[f64; 2]> {
        if let Self::Band(band) = self {
            return band.chord(o, d);
        }
        if let Self::Torus {
            centre,
            axis,
            major,
            minor,
        } = *self
        {
            return torus_chord(o - centre, d, axis, major, minor);
        }
        if let Self::Slab {
            foot,
            axis,
            radius,
            toward,
        } = *self
        {
            return slab_chord(o - foot, d, axis, radius, toward);
        }
        let (a, b, c) = self.quadratic(o, d)?;
        let disc = b * b - 4.0 * a * c;
        if !(disc > 0.0 && a != 0.0) {
            return None;
        }
        // the roots, without cancellation
        let q = -0.5 * (b + b.signum() * disc.sqrt());
        let (r0, r1) = (q / a, c / q);
        let (lo, hi) = (r0.min(r1), r0.max(r1));
        if !(lo.is_finite() && hi.is_finite()) {
            return None;
        }
        if a > 0.0 {
            // inside between the roots: for a cone, on the face's nappe where its middle is
            let mid = o + d * (0.5 * (lo + hi));
            let ours = match *self {
                Self::Cone { apex, axis, .. } => (mid - apex).dot(axis) > 0.0,
                _ => true,
            };
            return ours.then_some([lo, hi]);
        }
        // a cone's line steeper than its sides (only a cone's `a` can be negative): inside
        // before the first root and past the second, one ray in each nappe; the ray running
        // up the axis is the face's nappe's
        let Self::Cone { axis, .. } = *self else {
            return None;
        };
        Some(if d.dot(axis) > 0.0 {
            [hi, f64::INFINITY]
        } else {
            [f64::NEG_INFINITY, lo]
        })
    }

    /// `A`, `B` and `C` of the quadratic `A t^2 + B t + C` of the implicit form along `o + t d`,
    /// below zero inside (in a cone's other nappe too). `None` for a kind that is not one quadric.
    fn quadratic(&self, o: Point3, d: Vec3) -> Option<(f64, f64, f64)> {
        let perp = |w: Vec3, z: Vec3| w - z * w.dot(z);
        Some(match *self {
            Self::Cylinder { foot, axis, radius } => {
                let (e, pd) = (perp(o - foot, axis), perp(d, axis));
                (pd.dot(pd), 2.0 * e.dot(pd), e.dot(e) - radius * radius)
            }
            Self::Sphere { centre, radius } => {
                let e = o - centre;
                (d.dot(d), 2.0 * e.dot(d), e.dot(e) - radius * radius)
            }
            Self::Cone { apex, axis, slope } => {
                let e = o - apex;
                let (pe, pd) = (perp(e, axis), perp(d, axis));
                let (ez, dz, k2) = (e.dot(axis), d.dot(axis), slope * slope);
                (
                    pd.dot(pd) - k2 * dz * dz,
                    2.0 * (pe.dot(pd) - k2 * ez * dz),
                    pe.dot(pe) - k2 * ez * ez,
                )
            }
            Self::Torus { .. } | Self::Slab { .. } | Self::Band(_) => return None,
        })
    }

    /// The `t` at which the line `o + t d` is deepest in the solid by its implicit form, or
    /// nearest to it where it misses. `None` where there is no such place, as [`Self::quadratic`].
    pub(crate) fn deepest(&self, o: Point3, d: Vec3) -> Option<f64> {
        let (a, b, _) = self.quadratic(o, d)?;
        (a > 0.0).then_some(-0.5 * b / a)
    }

    /// The solid with its wall moved in by `by`, for the round kinds of [`Self::quadratic`]. `None`
    /// where nothing is left.
    pub(crate) fn thinner(&self, by: f64) -> Option<Self> {
        match *self {
            Self::Cylinder { foot, axis, radius } if radius > by => Some(Self::Cylinder {
                foot,
                axis,
                radius: radius - by,
            }),
            Self::Sphere { centre, radius } if radius > by => Some(Self::Sphere {
                centre,
                radius: radius - by,
            }),
            // the same cone, its apex moved in by `by` over the sine of the half angle
            Self::Cone { apex, axis, slope } if slope > 0.0 => Some(Self::Cone {
                apex: apex + axis * (by * (1.0 + slope * slope).sqrt() / slope),
                axis,
                slope,
            }),
            _ => None,
        }
    }

    /// How far `p` stands off the solid's wall, below zero inside, for the kinds of
    /// [`Self::thinner`].
    pub(crate) fn off(&self, p: Point3) -> Option<f64> {
        let from = |e: Vec3, axis: Vec3| (e - axis * e.dot(axis)).length();
        match *self {
            Self::Cylinder { foot, axis, radius } => Some(from(p - foot, axis) - radius),
            Self::Sphere { centre, radius } => Some((p - centre).length() - radius),
            Self::Cone { apex, axis, slope } => {
                let e = p - apex;
                Some((from(e, axis) - slope * e.dot(axis)) / (1.0 + slope * slope).sqrt())
            }
            Self::Torus { .. } | Self::Slab { .. } | Self::Band(_) => None,
        }
    }

    /// How far `p` stands out of the solid, negative inside it: a convex function of the point, as the
    /// solid is convex. [`Self::off`] for its kinds. A torus is its hull. A band has no closed form:
    /// the length of its chord along `d` on the nearer side of `p`, and `None` where that line misses it.
    pub(crate) fn off_along(&self, p: Point3, d: Vec3) -> Option<f64> {
        let split = |o: Point3, axis: Vec3| {
            let e = p - o;
            let along = e.dot(axis);
            (along, e - axis * along)
        };
        match *self {
            Self::Cylinder { .. } | Self::Sphere { .. } | Self::Cone { .. } => self.off(p),
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let (along, across) = split(centre, axis);
                Some(fmath::hypot((across.length() - major).max(0.0), along) - minor)
            }
            Self::Slab {
                foot,
                axis,
                radius,
                toward,
            } => {
                let across = split(foot, axis).1;
                Some((across - toward * across.dot(toward).max(0.0)).length() - radius)
            }
            Self::Band(band) => {
                let [lo, hi] = band.chord(p, d)?;
                Some(lo.max(-hi))
            }
        }
    }

    /// A bound `b` such that no point `at + q + t d` inside the solid with `|q| <= w` has
    /// `t < -b`, where `at` lies on the surface and `d` is a unit running into the solid. For a
    /// ball, a cylinder and a cone a bound on `|t|`, the solid's farthest reach from `at` along
    /// such lines: within `2 R` of `at` for a ball; for a cylinder the distance from the axis
    /// grows by `sin` of the line's angle to it per unit `t`, so `t sin <= 2 R + w`; for a cone
    /// that distance must stay within `slope` times the length along the axis, so
    /// `t (sin - slope |cos|) <= 2 R + w (1 + slope)` with `R` the radius at `at`. For a torus's
    /// hull (convex, `at` on its outer half) its tangent plane at `at` with outward normal `n`
    /// bounds it: inside, `q.n + t d.n <= 0`, so `t >= -w / |d.n|`. `None` where a line may run
    /// inside for ever (along a cylinder's axis, or within a cone's opening), or along a
    /// torus's tangent plane. A slab ([`EndSolid::Slab`]) is convex with `at` on its
    /// cylinder's half: its tangent plane there bounds it as the torus's hull's does.
    pub(crate) fn reach(&self, at: Point3, w: f64, d: Vec3) -> Option<f64> {
        let reach = match *self {
            Self::Sphere { radius, .. } => 2.0 * radius + w,
            Self::Cylinder { axis, radius, .. } => {
                let sin = (d - axis * d.dot(axis)).length();
                (2.0 * radius + w) / sin
            }
            Self::Cone { apex, axis, slope } => {
                let (cos, sin) = (d.dot(axis), (d - axis * d.dot(axis)).length());
                let room = sin - slope * cos.abs();
                if room <= 0.0 {
                    return None;
                }
                let rv = slope * (at - apex).dot(axis);
                (2.0 * rv + w * (1.0 + slope)) / room
            }
            Self::Torus {
                centre,
                axis,
                major,
                ..
            } => {
                let e = at - centre;
                let core = centre + unit(e - axis * e.dot(axis))? * major;
                let into = -d.dot(unit(at - core)?);
                if into <= 0.0 {
                    return None;
                }
                w / into
            }
            Self::Band(band) => return band.reach(at, w, d),
            Self::Slab { foot, axis, .. } => {
                let e = at - foot;
                let into = -d.dot(unit(e - axis * e.dot(axis))?);
                if into <= 0.0 {
                    return None;
                }
                w / into
            }
        };
        reach.is_finite().then_some(reach)
    }

    /// The solid made finite over the box `b`: a cylinder or cone `PAST` beyond `b` along its
    /// axis each way (the cone from its apex at the most), the whole ball, the whole torus. `None` where the
    /// box lies wholly behind a cone's apex.
    ///
    /// # Errors
    ///
    /// The maker's.
    pub(crate) fn made_on(
        &self,
        b: &Extent3d,
        body: &Brep,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, MakeError> {
        match self {
            Self::Band(band) => band.made(b, body, cx),
            _ => self.made(b, cx),
        }
    }

    /// The solid made finite over the box `b`, as [`EndSolid::made_on`] makes it but for a
    /// band, which needs its body's face (`None` here).
    ///
    /// # Errors
    ///
    /// The maker's.
    pub(crate) fn made(&self, b: &Extent3d, cx: &mut Cx<'_>) -> Result<Option<Brep>, MakeError> {
        let span = |o: Point3, axis: Vec3| {
            b.corners()
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let t = (*q - o).dot(axis);
                    (lo.min(t), hi.max(t))
                })
        };
        let hints = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let made = match *self {
            Self::Cylinder { foot, axis, radius } => {
                let (lo, hi) = span(foot, axis);
                let Some(frame) = Frame::toward_first(foot + axis * (lo - PAST), axis, &hints)
                else {
                    return Ok(None);
                };
                scx_make::cylinder(
                    &frame,
                    Length::from_mm(radius),
                    Length::from_mm(hi - lo + 2.0 * PAST),
                    cx,
                )?
                .body
            }
            Self::Cone { apex, axis, slope } => {
                let (lo, hi) = span(apex, axis);
                let (lo, hi) = ((lo - PAST).max(0.0), hi + PAST);
                if hi <= 0.0 {
                    return Ok(None);
                }
                let Some(frame) = Frame::toward_first(apex + axis * lo, axis, &hints) else {
                    return Ok(None);
                };
                scx_make::cone(
                    &frame,
                    [Length::from_mm(slope * lo), Length::from_mm(slope * hi)],
                    Length::from_mm(hi - lo),
                    cx,
                )?
                .body
            }
            Self::Sphere { centre, radius } => {
                let Some(frame) = Frame::toward_first(centre, hints[1], &hints) else {
                    return Ok(None);
                };
                scx_make::sphere(&frame, Length::from_mm(radius), cx)?.body
            }
            // the whole tube: over the region it is the hull ([`EndWall::holds`])
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let Some(frame) = Frame::toward_first(centre, axis, &hints) else {
                    return Ok(None);
                };
                scx_make::torus(&frame, Length::from_mm(major), Length::from_mm(minor), cx)?.body
            }
            // the half disc and its strip run `PAST` beyond the box along `toward`, turned to
            // the frame's x and y (y = axis x toward), extruded `PAST` beyond the box along the
            // axis each way
            Self::Band(_) => return Ok(None),
            Self::Slab {
                foot,
                axis,
                radius,
                toward,
            } => {
                let (lo, hi) = span(foot, axis);
                let (_, far) = span(foot, toward);
                let Some(frame) = Frame::new(foot, axis, toward) else {
                    return Ok(None);
                };
                let (r, l) = (radius, far.max(0.0) + PAST);
                let pt = Point2::new;
                let segs = vec![
                    Segment::line(pt(0.0, -r), pt(l, -r)),
                    Segment::line(pt(l, -r), pt(l, r)),
                    Segment::line(pt(l, r), pt(0.0, r)),
                    Segment::arc(pt(0.0, 0.0), pt(0.0, r), pt(0.0, -r), Sense::Forward),
                ];
                let region = Region::new(segs, Vec::new(), cx.doc.resolution())?;
                scx_make::extrude(
                    &region,
                    &frame,
                    scx_make::Span::new(Length::from_mm(lo - PAST), Length::from_mm(hi + PAST)),
                    cx,
                )?
                .body
            }
        };
        Ok(Some(made))
    }

    /// The convex hull of a solid torus ([`EndSolid::Torus`]) made whole (row PF4687): the
    /// slab `|z| <= minor` within `major` of the axis and the tube's outer half beyond, the
    /// rectangle and half disc of its meridian turned a whole turn about the axis. Its discs
    /// stand for the planar faces a capped end runs on ([`EndWall::capped`]). `None` for any
    /// other solid.
    ///
    /// # Errors
    ///
    /// The maker's.
    pub(crate) fn hull_made(&self, cx: &mut Cx<'_>) -> Result<Option<Brep>, MakeError> {
        let Self::Torus {
            centre,
            axis,
            major,
            minor,
        } = *self
        else {
            return Ok(None);
        };
        // the frame's y along the axis (a revolve turns about its frame's y)
        let hints = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let Some(x) = hints
            .iter()
            .map(|h| *h - axis * h.dot(axis))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .and_then(unit)
        else {
            return Ok(None);
        };
        let Some(frame) = Frame::new(centre, x.cross(axis), x) else {
            return Ok(None);
        };
        let pt = Point2::new;
        let segs = vec![
            Segment::line(pt(0.0, -minor), pt(major, -minor)),
            Segment::arc(
                pt(major, 0.0),
                pt(major, -minor),
                pt(major, minor),
                Sense::Forward,
            ),
            Segment::line(pt(major, minor), pt(0.0, minor)),
            Segment::line(pt(0.0, minor), pt(0.0, -minor)),
        ];
        let region = Region::new(segs, Vec::new(), cx.doc.resolution())?;
        Ok(Some(
            scx_make::revolve(&region, &frame, Turn::Full, cx)?.body,
        ))
    }
}

impl EndSolid {
    /// Whether the convex hull of `pts` lies where the solid is the tube it stands for:
    /// always but for a torus, where the hull must keep at least `major` from the axis. The
    /// hull's projection square to the axis is a convex polygon whose edges are among the
    /// segments between the points: the axis lies outside it when every segment keeps
    /// farther from the axis than half the points' spread (a point inside lies within that
    /// of an edge), and then its distance from the hull is the least of the segments'.
    pub(crate) fn within(&self, pts: &[Point3]) -> bool {
        let Self::Torus {
            centre,
            axis,
            major,
            ..
        } = *self
        else {
            return true;
        };
        let flat: Vec<Vec3> = pts
            .iter()
            .map(|p| {
                let e = *p - centre;
                e - axis * e.dot(axis)
            })
            .collect();
        let (mut near, mut spread) = (f64::INFINITY, 0.0_f64);
        for (i, a) in flat.iter().enumerate() {
            for b in flat.iter().skip(i) {
                let ab = *b - *a;
                let len2 = ab.dot(ab);
                let s = if len2 > 0.0 {
                    (-a.dot(ab) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                near = near.min((*a + ab * s).length());
                spread = spread.max(len2.sqrt());
            }
        }
        near >= major && near > 0.5 * spread
    }
}

/// The interval of `t` where `e + t d` (from the torus's centre) lies in the convex hull of
/// the solid torus of radii `major` and `minor` about the unit `axis` ([`EndSolid::Torus`]).
/// Its boundary is the tube's outer half (where the distance `rho` from the axis is `major`
/// or more) and the two discs `z = +-minor`, `rho <= major`. The line meets the tube where
/// `(|p|^2 + major^2 - minor^2)^2 = 4 major^2 rho^2`, a quartic in `t`; those roots on the
/// outer half and the discs' crossings within `major` are the boundary's points on the line.
/// A line meets a convex boundary twice: the least and the greatest. `None` where the line
/// misses the hull or only touches it.
fn torus_chord(e: Vec3, d: Vec3, axis: Vec3, major: f64, minor: f64) -> Option<[f64; 2]> {
    let (ez, dz) = (e.dot(axis), d.dot(axis));
    // |p|^2, rho^2 and the tube's quadratic G = |p|^2 + major^2 - minor^2, low order first
    let p2 = [e.dot(e), 2.0 * e.dot(d), d.dot(d)];
    let rho2 = [p2[0] - ez * ez, p2[1] - 2.0 * ez * dz, p2[2] - dz * dz];
    let g = [p2[0] + major * major - minor * minor, p2[1], p2[2]];
    let m = 4.0 * major * major;
    let quartic = [
        g[0] * g[0] - m * rho2[0],
        2.0 * g[0] * g[1] - m * rho2[1],
        g[1] * g[1] + 2.0 * g[0] * g[2] - m * rho2[2],
        2.0 * g[1] * g[2],
        g[2] * g[2],
    ];
    let rho = |t: f64| (rho2[0] + t * (rho2[1] + t * rho2[2])).max(0.0).sqrt();
    let mut ts: Vec<f64> = scx_algo::polynomial::solve_quartic(&quartic, 0.0)
        .as_slice()
        .iter()
        .copied()
        .filter(|t| rho(*t) >= major)
        .collect();
    if dz != 0.0 {
        for z in [minor, -minor] {
            let t = (z - ez) / dz;
            if rho(t) <= major {
                ts.push(t);
            }
        }
    }
    let lo = ts.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !(lo < hi && lo.is_finite() && hi.is_finite()) {
        return None;
    }
    // the middle inside: not a touch
    let t = 0.5 * (lo + hi);
    let z = ez + t * dz;
    (z.abs() < minor && rho(t) < major + (minor * minor - z * z).sqrt()).then_some([lo, hi])
}

/// Whether the straight edge on `curve`, ending at `at`, a point of `s`, is shown to go nowhere
/// deeper than `tol` into the solid `s` bounds, carried on along its line ([`line_touches`]).
///
/// The line is `curve`'s as stored, not the unit direction a round is built on: for a NURBS
/// curve that one joins two evaluated points, each rounded, which far out turns a short edge
/// enough to change the answer. Its direction is the last pole less the first, by their stored
/// numerators and weights, exactly but for one enclosure at the end. The curve lies in its
/// poles' hull, so it stands no farther off the line through `at` along that direction than
/// the farthest pole (a pole's rounding, a bow within the resolution, a vertex beside the
/// curve): that much is taken off `tol`. `false` for any other curve, or a weight not above 0.
pub(crate) fn edge_touches(s: &Surface, at: Point3, curve: &Curve, tol: f64) -> bool {
    stored_line(curve, at).is_some_and(|(along, off)| {
        let room = Ivl::difference(tol, off).lo;
        room >= 0.0 && line_touches(s, at, along, room)
    })
}

/// The direction of the line `curve` is stored on, of any length, and how far at the most the
/// curve stands off that line through `at` ([`edge_touches`]).
fn stored_line(curve: &Curve, at: Point3) -> Option<([Ivl; 3], f64)> {
    let exact = |v: [f64; 3]| v.map(Expansion::of);
    // a pole as its stored numerator and weight
    let (along, poles): ([Expansion; 3], Vec<([f64; 3], f64)>) = match curve {
        Curve::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            (exact([d.x, d.y, d.z]), vec![([o.x, o.y, o.z], 1.0)])
        }
        Curve::Nurbs(n) => {
            let poles: Vec<([f64; 3], f64)> = match (n.weighted_points(), n.weights()) {
                (Some(h), Some(w)) => h.iter().copied().zip(w.iter().copied()).collect(),
                _ => n.points().iter().map(|p| (*p, 1.0)).collect(),
            };
            let ((a, wa), (b, wb)) = (*poles.first()?, *poles.last()?);
            let (wa, wb) = (Expansion::of(wa), Expansion::of(wb));
            let ([ax, ay, az], [bx, by, bz]) = (exact(a), exact(b));
            let less = |b: Expansion, a: Expansion| b.mul(&wa).sub(&a.mul(&wb));
            ([less(bx, ax), less(by, ay), less(bz, az)], poles)
        }
        _ => return None,
    };
    let [dx, dy, dz] = &along;
    let enclosed = [dx.enclosure(), dy.enclosure(), dz.enclosure()];
    let length = dot(enclosed, enclosed).sqrt();
    if !length.is_positive() {
        return None;
    }
    let mut off = 0.0_f64;
    for (h, w) in poles {
        if w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let weight = Expansion::of(w);
        let from = |h: f64, a: f64| Expansion::of(h).sub(&weight.mul(&Expansion::of(a)));
        let [hx, hy, hz] = h;
        let (x, y, z) = (from(hx, at.x), from(hy, at.y), from(hz, at.z));
        let across = [
            y.mul(dz).sub(&z.mul(dy)).enclosure(),
            z.mul(dx).sub(&x.mul(dz)).enclosure(),
            x.mul(dy).sub(&y.mul(dx)).enclosure(),
        ];
        let far = dot(across, across).sqrt() / (length * Ivl::from(w));
        off = off.max(far.hi);
    }
    off.is_finite().then_some((enclosed, off))
}

/// Whether the line through `at`, a point of `s`, along some direction in `along`, of any
/// length, is shown to go nowhere deeper than `tol` into the solid `s` bounds
/// ([`EndSolid::of`]), whichever it is: the whole line misses the solid inset by `tol`. Which side the line runs on past `at` is then not to be read from
/// [`EndSolid::chord`], whose two roots are one but for rounding.
///
/// Everything is read from `at` less the origin of the surface's own frame, in intervals: no
/// other point of the surface is worked out in the world, where far out it would be rounded (a
/// cone's apex). So rounding can only turn the answer to `false`: deeper, or not shown. So is
/// a line within rounding of a cylinder's axis direction or of a cone's rulings.
/// - Cylinder and ball: the line's distance from the axis or the centre.
/// - Cone: inset, the same cone with its circle less by `tol sqrt(1 + k^2)`, `k` its slope;
///   the line misses its nappe.
/// - Torus, by its hull ([`EndSolid::Torus`]), whose inset is the hull with a tube `tol`
///   thinner: a plane holding the line, square to the surface's normal at `at` but for the
///   line's lean, has that hull on one side. Exact where the line leans within a plane
///   through the axis; leaning along the core circle a touch may go unshown.
fn line_touches(s: &Surface, at: Point3, along: [Ivl; 3], tol: f64) -> bool {
    let sq = |v: [Ivl; 3]| dot(v, v);
    let from = |f: &Frame| {
        let o = f.origin();
        [
            Ivl::difference(at.x, o.x),
            Ivl::difference(at.y, o.y),
            Ivl::difference(at.z, o.z),
        ]
    };
    match s {
        Surface::Cylinder(c) => {
            let r = Ivl::difference(c.radius().mm(), tol);
            let across = cross(ivls(c.frame().z().into()), along);
            let off = dot(from(c.frame()), across);
            r.is_positive() && (off.square() - r.square() * sq(across)).is_positive()
        }
        Surface::Sphere(b) => {
            let r = Ivl::difference(b.radius().mm(), tol);
            let off = cross(from(b.frame()), along);
            r.is_positive() && (sq(off) - r.square() * sq(along)).is_positive()
        }
        Surface::Cone(c) => {
            let (w, z) = (from(c.frame()), ivls(c.frame().z().into()));
            let k = Ivl::from(c.slope());
            // the inset cone's radius at the height of `at + t d` is `rho + t m`, positive on
            // the face's nappe; all lengths times the axis's own, which is 1 but for rounding
            let thin = Ivl::from(tol) * (Ivl::from(1.0) + k.square()).sqrt();
            let rho = (Ivl::from(c.radius().mm()) - thin) * sq(z).sqrt() + k * dot(w, z);
            let m = k * dot(along, z);
            // `|(w + t d) x z|^2 - (rho + t m)^2 = a t^2 + 2 b t + c`, negative inside either
            // nappe
            let (p, q) = (cross(w, z), cross(along, z));
            let a = sq(q) - m.square();
            let b = dot(p, q) - rho * m;
            let c = sq(p) - rho.square();
            // flatter than the rulings, a line meets one nappe at the most, about `t = -b / a`
            a.is_positive()
                && ((a * c - b.square()).is_positive() || (b * m - a * rho).is_positive())
        }
        Surface::Torus(t) => {
            let (major, minor) = (t.major().mm(), t.minor().mm());
            let axis: Vec3 = t.frame().z().into();
            let tube = Ivl::difference(minor, tol);
            let e = at - t.frame().origin();
            let flat = e - axis * e.dot(axis);
            let Some(d) = unit(Vec3::from(along.map(Ivl::mid))) else {
                return false;
            };
            // the normal at `at`, from the nearest point of the core circle's disc
            let normal = e - flat * (major / flat.length().max(major));
            let n = ivls(normal - d * normal.dot(d));
            let ring = (sq(cross(n, ivls(axis))) / sq(ivls(axis))).sqrt();
            // `n` is square to the line but for rounding, over all of it near the hull
            let reach = 2.0 * (e.length() + major + minor);
            let slip = Ivl::from(dot(n, along).mag()) * Ivl::from(reach) / sq(along).sqrt();
            let hull = Ivl::from(major) * ring + tube * sq(n).sqrt();
            minor < major
                && tube.is_positive()
                && (dot(n, from(t.frame())) - slip - hull).is_positive()
        }
        _ => false,
    }
}

/// The vector `v` as point intervals.
fn ivls(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

/// The interval of `t` where `e + t d` (from the slab's foot) lies in the slab of
/// [`EndSolid::Slab`]: in the plane square to `axis`, `a` along `toward` and `b` along
/// `axis x toward`, the strip `|b| <= radius`, `a >= 0` and the disc `a^2 + b^2 <= radius^2`.
/// Its boundary is the strip's two lines where `a >= 0` and the circle where `a <= 0`; a line
/// meets that convex boundary at the least and the greatest of those crossings, or runs on in
/// the strip for ever along `toward`. `None` where the line misses the slab or only touches
/// it.
fn slab_chord(e: Vec3, d: Vec3, axis: Vec3, radius: f64, toward: Vec3) -> Option<[f64; 2]> {
    let n = axis.cross(toward);
    let (a0, da, b0, db) = (e.dot(toward), d.dot(toward), e.dot(n), d.dot(n));
    let mut ts: Vec<f64> = Vec::new();
    if db != 0.0 {
        for b in [radius, -radius] {
            let t = (b - b0) / db;
            if a0 + t * da >= 0.0 {
                ts.push(t);
            }
        }
    } else if b0.abs() < radius && da != 0.0 {
        // along the strip: inside for ever on `toward`'s side
        ts.push(if da > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        });
    }
    // the circle a^2 + b^2 = radius^2: A t^2 + B t + C = 0
    let (qa, qb, qc) = (
        da * da + db * db,
        2.0 * (a0 * da + b0 * db),
        a0 * a0 + b0 * b0 - radius * radius,
    );
    let disc = qb * qb - 4.0 * qa * qc;
    if qa > 0.0 && disc > 0.0 {
        let q = -0.5 * (qb + qb.signum() * disc.sqrt());
        for t in [q / qa, qc / q] {
            if t.is_finite() && a0 + t * da <= 0.0 {
                ts.push(t);
            }
        }
    }
    let lo = ts.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if lo >= hi || lo.is_nan() || hi.is_nan() {
        return None;
    }
    // the middle inside: not a touch (a line running on for ever is inside past its entry)
    let t = if lo.is_finite() && hi.is_finite() {
        0.5 * (lo + hi)
    } else if lo.is_finite() {
        lo + 1.0
    } else {
        hi - 1.0
    };
    let (a, b) = (a0 + t * da, b0 + t * db);
    let inside = if a >= 0.0 {
        b.abs() < radius
    } else {
        a * a + b * b < radius * radius
    };
    inside.then_some([lo, hi])
}

/// A region's end on a curved end face's surface continued ([`crate::crease`]'s
/// `Cut::end_wall`): the solid, whether the region is kept inside it, and the lines through
/// the section's hull's corners, from the end vertex along the edge into it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct EndWall {
    pub(crate) solid: EndSolid,
    /// The edge runs inside the solid: the region is kept inside it (else less it).
    pub(crate) inside: bool,
    /// The end vertex's point and the unit direction from it along the edge.
    at: Point3,
    d: Vec3,
    /// The section's hull's corners, from the edge (a triangle repeats its last).
    hull: [Vec3; 4],
    /// How far along `d` from `at` the region's end plane stands.
    plane: f64,
    /// For a turned round's end on a wall ([`EndWall::turned`]), the angles the wall's face
    /// covers about its axis: the solid stands for the wall only there.
    cover: Option<WallCover>,
    /// For a turned round's end on a wall whose face does not cover the band
    /// ([`EndWall::on_foot`], row PF4003): the wall's real foot is carried down instead of the
    /// cylinder's solid.
    foot: Option<Foot>,
    /// A torus end whose hull's disc a planar face of the body lies on, the face the region's
    /// rails end on (row PF4687, [`EndWall::capped`]): the region is kept in the whole hull.
    capped: bool,
    /// A cylinder end whose face stops at a crease a rail runs past (row PF7049,
    /// [`EndWall::creased`]).
    crease: Option<Crease>,
    /// What each rail runs past a crease by that is too thin to cut and is left on the cylinder.
    tips: [Option<crate::crease::Tip>; 2],
}

/// The plane face beyond a crease along a line of a cylinder end face (row PF7049): past the
/// line through `at`, on the side of the unit `beyond`, the end lies on the plane through `at`
/// of unit normal `up`, toward the region.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Crease {
    pub(crate) at: Point3,
    pub(crate) beyond: Vec3,
    pub(crate) up: Vec3,
    /// Whether the end face's surface ends the region past the crease too, whichever of the two
    /// is met first (row PF6974: the plane rises from the other end face's short side edge).
    pub(crate) both: bool,
    /// A second crease along the first, where that plane face stops and another goes on: a point
    /// of it on the second plane and that plane's unit normal, toward the region (row PF6974).
    pub(crate) then: Option<(Point3, Vec3)>,
}

/// The foot of what stands on a flat face, carried down through a round's band (row PF4003,
/// the pin's `wall_carried_down` `P`: the body's section just above the face, `foot`, moved
/// down by `down`): the slab of the body from the face's plane (through `level`, `up` its
/// unit outward normal) up by `height`, moved by `depth` against `up`. The pin's constants:
/// `height` 1.5 and `depth` 1.25 times the radius (`DEPTH` + `MARGIN`, `DEPTH`), so the foot
/// runs from a quarter radius above the face to 1.25 below it, past the round's band.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Foot {
    pub(crate) level: Point3,
    pub(crate) up: Vec3,
    pub(crate) height: f64,
    pub(crate) depth: f64,
    /// The end face the round ends on (named where the foot is not upright).
    pub(crate) face: scx_brep::FaceId,
}

impl Foot {
    /// The pin's `DEPTH`: how far below the face the walls are carried down, per radius.
    const DEPTH: f64 = 1.25;
    /// The pin's `MARGIN`: how far past that the slab reaches, per radius.
    const MARGIN: f64 = 0.25;

    /// The foot of a round of `radius` on the face through `level` of outward normal `up`.
    pub(crate) fn of(level: Point3, up: Vec3, radius: f64, face: scx_brep::FaceId) -> Self {
        Self {
            level,
            up,
            height: (Self::DEPTH + Self::MARGIN) * radius,
            depth: Self::DEPTH * radius,
            face,
        }
    }
}

impl EndWall {
    /// The end wall at `at` (the end vertex, on the surface `s`) of a round whose edge runs
    /// from it along the unit `d`, its section within the convex hull of `hull` (offsets from
    /// the edge, square to it), and how far along `d` from `at` the region's end plane stands
    /// (negative: past the vertex). `None` for a surface the module does not take, an edge
    /// along the surface, or where the surface does not end every line of the region (the
    /// section reaches past the solid, or the plane cannot lie in every line's interval).
    pub(crate) fn cut(s: &Surface, at: Point3, d: Vec3, hull: [Vec3; 4]) -> Option<(Self, f64)> {
        Self::cut_in(&EndSolid::of(s)?, at, d, hull)
    }

    /// [`EndWall::cut`] on the solid `solid` (a band's, row PF5189, [`Band`]).
    pub(crate) fn cut_in(
        solid: &EndSolid,
        at: Point3,
        d: Vec3,
        hull: [Vec3; 4],
    ) -> Option<(Self, f64)> {
        // a torus's end vertex on the tube's outer half, where it is the hull
        if !solid.within(&[at]) {
            return None;
        }
        // which side the edge runs on: its own line meets the surface at `at`, t = 0
        let [lo, hi] = solid.chord(at, d)?;
        let inside = lo + hi > 0.0;
        let w = hull.iter().fold(0.0_f64, |m, q| m.max(q.length()));
        let plane = if inside {
            // past the farthest point of the solid any line reaches
            -(solid.reach(at, w, d)? + w)
        } else {
            // inside every line's interval: past the latest exit, before the earliest entry.
            // As near the entries as their own spread (how far the surface falls away over the
            // section), so the region and the solid run no deeper into each other than the end
            // needs; midway to the exits where that is past them
            let (mut exit, mut entry, mut last) =
                (f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
            for q in hull {
                let [lo, hi] = solid.chord(at + q, d)?;
                exit = exit.max(lo);
                entry = entry.min(hi);
                last = last.max(hi);
            }
            // the corners all enter level where they stand as far to either side of a cylinder's axis:
            // they show no spread, and the middles of the section's sides do (row PF12130)
            if entry == last {
                let [a, b, c, e] = hull;
                for (p, q) in [(a, b), (b, c), (c, e), (e, a)] {
                    if let Some([_, hi]) = solid.chord(at + (p + q) * 0.5, d) {
                        last = last.max(hi);
                    }
                }
            }
            if !(exit < entry && entry < last && last.is_finite()) {
                return None;
            }
            let near = entry - (last - entry);
            if near > exit {
                near
            } else {
                0.5 * (exit + entry)
            }
        };
        Some((
            Self {
                solid: *solid,
                inside,
                at,
                d,
                hull,
                plane,
                cover: None,
                foot: None,
                capped: false,
                crease: None,
                tips: [None; 2],
            },
            plane,
        ))
    }

    /// A turned round's end on a cylinder `s` whose axis runs along the turn's `axis` (row
    /// PF3898, the pin's `wall_carried_down`, #30079: a round under a taller wall standing on
    /// the face it rolls on, the wall's foot carried down through the round). `near` is the
    /// region's section at the end vertex: the edge's point there, the unit direction from it
    /// square to the axis away from the axis, and the section's extent along that direction
    /// from the edge's point (the section lies in the plane of the axis and that direction).
    ///
    /// The solid is the same in every plane square to the axis (a disc), and the circle about
    /// the turn's axis through each point of the region lies in one such plane: a circle meets
    /// a disc in one arc. Where the end section lies in the solid (but for the edge's point, on
    /// its surface at most: a tangent end such as #24512's, where the edge touches the wall's
    /// circle), each such arc holds the end, so the region less the solid keeps on every
    /// circle exactly its part before the cylinder, whatever the plane through the axis at the
    /// vertex the turn stops on: the round ended on the wall carried on down through it.
    /// `uv` is the end face's extent in the cylinder's uv: the angles it covers, read by
    /// [`EndWall::covers_turn`] and [`EndWall::covers_hull`].
    /// `None` for any other surface, an axis not along the turn's, or an end section not so.
    pub(crate) fn turned(
        s: &Surface,
        uv: Extent2d,
        axis: Vec3,
        near: (Point3, Vec3, [f64; 2]),
        tol: f64,
    ) -> Option<Self> {
        let solid = EndSolid::of(s)?;
        let (EndSolid::Cylinder { axis: a, .. }, Surface::Cylinder(c)) = (solid, s) else {
            return None;
        };
        if a.cross(axis).length() > 1e-12 {
            return None;
        }
        let (at, out, [lo, hi]) = near;
        let [clo, chi] = solid.chord(at, out)?;
        // the edge's point on the surface, the section in the solid from there
        if !(clo.abs() <= tol && clo <= lo + tol && hi < chi - tol && lo < hi) {
            return None;
        }
        Some(Self {
            solid,
            inside: false,
            at,
            d: out,
            hull: [Vec3::new(0.0, 0.0, 0.0); 4],
            plane: 0.0,
            cover: Some(WallCover::of(c, uv)),
            foot: None,
            capped: false,
            crease: None,
            tips: [None; 2],
        })
    }

    /// This end with the wall's real foot `foot` carried down in place of the cylinder's
    /// solid (row PF4003): where the wall's face does not cover the band
    /// ([`EndWall::covers_turn`] fails), another face of the wall stands over part of it.
    pub(crate) fn on_foot(self, foot: Foot) -> Self {
        Self {
            foot: Some(foot),
            ..self
        }
    }

    /// Whether the end is on the cylinder `c`, whole or the slab of it.
    pub(crate) fn on_cylinder(&self, c: &Cylinder) -> bool {
        let of = Surface::Cylinder(*c);
        let (
            Some(EndSolid::Cylinder { foot, axis, radius }),
            EndSolid::Cylinder {
                foot: f,
                axis: a,
                radius: r,
            }
            | EndSolid::Slab {
                foot: f,
                axis: a,
                radius: r,
                ..
            },
        ) = (EndSolid::of(&of), self.solid)
        else {
            return false;
        };
        foot == f && axis == a && radius == r
    }

    /// This end kept inside the torus's whole hull (row PF4687): where the region, kept inside
    /// the solid, reaches nearer the axis than the core radius, and the planar face its rails
    /// end on lies on the hull's disc there (checked by the caller), the hull is the body's
    /// end over the whole region: the disc where the face is, the tube beyond the face's edge
    /// on it. `None` for a solid other than a torus or an end not kept inside.
    pub(crate) fn capped(self) -> Option<Self> {
        (self.inside && matches!(self.solid, EndSolid::Torus { .. })).then_some(Self {
            capped: true,
            ..self
        })
    }

    /// This end, kept inside a cylinder's solid, kept instead inside the slab of that cylinder
    /// and the plane face tangent to it that it runs on into along the unit `toward` (row
    /// PF5188, [`EndSolid::Slab`]): where the region's rails end on that face past the
    /// tangent line (checked by the caller), the face and the cylinder close over the region
    /// as the slab's strip and half disc do. The end plane is placed again past the slab's
    /// reach. `None` for a solid other than a cylinder, an end not kept inside, or an end
    /// vertex off the slab's cylinder half.
    pub(crate) fn slab(self, toward: Vec3) -> Option<(Self, f64)> {
        let EndSolid::Cylinder { foot, axis, radius } = self.solid else {
            return None;
        };
        if !self.inside || (self.at - foot).dot(toward) > 0.0 {
            return None;
        }
        let solid = EndSolid::Slab {
            foot,
            axis,
            radius,
            toward,
        };
        let w = self.hull.iter().fold(0.0_f64, |m, q| m.max(q.length()));
        let plane = -(solid.reach(self.at, w, self.d)? + w);
        Some((
            Self {
                solid,
                plane,
                ..self
            },
            plane,
        ))
    }

    /// This end, kept inside a cylinder's solid, kept past the crease `c` over the plane face
    /// beyond it instead (row PF7049): where the region's rails run past the crease and end on
    /// that face (checked by the caller), the cylinder's face up to the crease and the plane
    /// face past it, both continued over the region, are the end of what it fills. The end
    /// plane is placed past where the region's lines meet the plane too. `None` for a solid
    /// other than a cylinder, an end not kept inside, or a plane along the edge.
    pub(crate) fn creased(self, c: Crease) -> Option<(Self, f64)> {
        if self.crease.is_some() {
            return None;
        }
        // the surface ends every line of the region already
        if c.both {
            return Some((
                Self {
                    crease: Some(c),
                    ..self
                },
                self.plane,
            ));
        }
        if !self.inside || !matches!(self.solid, EndSolid::Cylinder { .. }) {
            return None;
        }
        let w = self.hull.iter().fold(0.0_f64, |m, q| m.max(q.length()));
        let mut plane = self.plane;
        for (at, up) in core::iter::once((c.at, c.up)).chain(c.then) {
            let rise = self.d.dot(up);
            if rise.is_nan() || rise <= 0.0 {
                return None;
            }
            plane = self.hull.iter().fold(plane, |m, q| {
                m.min((at - (self.at + *q)).dot(up) / rise - w)
            });
        }
        plane.is_finite().then_some((
            Self {
                crease: Some(c),
                plane,
                ..self
            },
            plane,
        ))
    }

    /// This end with the parts past a crease it is left on the cylinder over (row PF7049).
    pub(crate) fn with_tips(self, tips: [Option<crate::crease::Tip>; 2]) -> Self {
        Self { tips, ..self }
    }

    /// This end with one more such part (row PF6974). `None` where both rails left one already.
    pub(crate) fn with_tip(mut self, tip: crate::crease::Tip) -> Option<Self> {
        *self.tips.iter_mut().find(|t| t.is_none())? = Some(tip);
        Some(self)
    }

    /// The parts past a crease left on the cylinder ([`EndWall::with_tips`]).
    pub(crate) fn tips(self) -> impl Iterator<Item = crate::crease::Tip> {
        self.tips.into_iter().flatten()
    }

    /// The crease the end runs past ([`EndWall::creased`]).
    pub(crate) fn crease(&self) -> Option<Crease> {
        self.crease
    }

    /// Whether the end is kept in the torus's whole hull ([`EndWall::capped`]).
    pub(crate) fn is_capped(&self) -> bool {
        self.capped
    }

    /// The section's hull's corners at the end vertex, and the unit direction along the edge.
    pub(crate) fn lines(&self) -> (Point3, Vec3, [Vec3; 4]) {
        (self.at, self.d, self.hull)
    }

    /// The foot carried down, for an end [`EndWall::on_foot`].
    pub(crate) fn foot(&self) -> Option<Foot> {
        self.foot
    }

    /// Whether the end face of a wall ([`EndWall::turned`]) covers every angle about its axis
    /// at which a turned region meets its solid (row PF3898's wall guard): the region turns
    /// about `centre` and the unit `axis` (along the wall's) by `sweep` from its start, where
    /// the unit `start` points from the axis square to it, and reaches `[lo, hi]` from the
    /// turn's axis. Where it does not, another face (a plane running on from the wall, a face
    /// the wall's cylinder only bounds below the top) stands over part of the band the solid
    /// would take, and the solid is not the wall there. False for any other end.
    pub(crate) fn covers_turn(
        &self,
        centre: Point3,
        start: Vec3,
        axis: Vec3,
        sweep: f64,
        [lo, hi]: [f64; 2],
        tol: f64,
    ) -> bool {
        self.cover.is_some_and(|c| {
            c.holds(
                &c.meets_turn(centre, start, axis, sweep, [lo, hi], tol),
                tol,
            )
        })
    }

    /// [`EndWall::covers_turn`] for a straight region: the convex hull of `pts`.
    pub(crate) fn covers_hull(&self, pts: &[Point3], tol: f64) -> bool {
        self.cover
            .is_some_and(|c| c.holds(&c.meets_hull(pts, tol), tol))
    }

    /// Whether a section lying in a plane that holds the solid's axis (`o` a point of it, the
    /// unit `out` square to the axis in it, `[lo, hi]` the section's extent along `out` from
    /// `o`) is clear of the solid, a cylinder's: the solid meets that plane in a strip along
    /// the axis, the chord of the line through `o` along `out`. Any other solid is not clear.
    pub(crate) fn clear(&self, (o, out, [lo, hi]): (Point3, Vec3, [f64; 2]), tol: f64) -> bool {
        if !matches!(self.solid, EndSolid::Cylinder { .. }) {
            return false;
        }
        self.solid
            .chord(o, out)
            .is_none_or(|[c0, c1]| c1 < lo - tol || c0 > hi + tol)
    }

    /// [`EndWall::clear`] for a section given by points `pts` (the edge's point first) lying in
    /// a plane along the solid's axis (a straight round's section square to its edge, the edge
    /// square to the axis): read along the line their projections square to the axis lie on.
    /// Not clear where they project to one point.
    pub(crate) fn clear_of(&self, pts: &[Point3], tol: f64) -> bool {
        let EndSolid::Cylinder { axis, .. } = self.solid else {
            return false;
        };
        let Some(&o) = pts.first() else {
            return false;
        };
        let perp = |w: Vec3| w - axis * w.dot(axis);
        let Some(far) = pts
            .iter()
            .map(|p| perp(*p - o))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
        else {
            return false;
        };
        let Some(out) = unit(far) else {
            return false;
        };
        let (lo, hi) = pts
            .iter()
            .map(|p| perp(*p - o).dot(out))
            .fold((0.0_f64, 0.0_f64), |(lo, hi), x| (lo.min(x), hi.max(x)));
        self.clear((o, out, [lo, hi]), tol)
    }

    /// Whether every line from the points `pts` along the unit `d` runs on away from the
    /// cylinder's axis, or level with it (its distance from the axis is convex along the line,
    /// so then it never falls again): what of such a line lies in the solid is the part next to
    /// its start. Over the convex hull of `pts` the rate is linear in the start, so the points
    /// decide. Not for any other solid.
    pub(crate) fn moves_off(&self, pts: &[Point3], d: Vec3) -> bool {
        let EndSolid::Cylinder { foot, axis, .. } = self.solid else {
            return false;
        };
        let perp = |w: Vec3| w - axis * w.dot(axis);
        let dp = perp(d);
        pts.iter().all(|p| perp(*p - foot).dot(dp) >= 0.0)
    }

    /// Whether the region, from the end plane to its other end on the plane through `at` of
    /// normal `n`, is cut by the solid as the module says. For a region kept inside the
    /// solid, its other end must lie inside it on every line through the hull's corners:
    /// each line's interval must run from the end vertex's side up to that plane (the entry
    /// depth being concave over the hull, its corners decide). For a torus, the region (within
    /// the convex hull of its lines' ends at both planes) must lie where the tube is its hull
    /// ([`EndSolid::within`]).
    pub(crate) fn holds(&self, at: Point3, n: Vec3) -> bool {
        let torus = matches!(self.solid, EndSolid::Torus { .. });
        if !self.inside && !torus {
            return true;
        }
        let den = self.d.dot(n);
        if den == 0.0 {
            return false;
        }
        let far = |q: &Vec3| (at - (self.at + *q)).dot(n) / den;
        if torus && !self.capped {
            let ends: Vec<Point3> = self
                .hull
                .iter()
                .flat_map(|q| {
                    let o = self.at + *q;
                    [o + self.d * self.plane, o + self.d * far(q)]
                })
                .collect();
            if !self.solid.within(&ends) {
                return false;
            }
        }
        !self.inside
            || self.hull.iter().all(|q| {
                let t = far(q);
                self.solid
                    .chord(self.at + *q, self.d)
                    .is_some_and(|[_, hi]| t < hi)
            })
    }
}

/// The angles a wall's face covers about its cylinder's axis (row PF3898's wall guard), and
/// the angles at which a region's projection along the axis meets the cylinder's disc. All in
/// the plane square to the axis through the frame's origin, angles from the frame's x towards
/// its y, as the cylinder's own (`scx_surface::Cylinder::to_step`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct WallCover {
    o: Point3,
    x: Vec3,
    y: Vec3,
    radius: f64,
    /// The face's angles, from `from` to `to`: a whole turn or more for a face all round.
    from: f64,
    to: f64,
}

impl WallCover {
    /// The cover of a face of the cylinder `c` whose region reaches `uv` in its uv.
    fn of(c: &Cylinder, uv: Extent2d) -> Self {
        let f = c.frame();
        Self {
            o: f.origin(),
            x: *f.x(),
            y: *f.y(),
            radius: c.radius().mm(),
            from: c.to_step(uv.min()).x,
            to: c.to_step(uv.max()).x,
        }
    }

    /// `p` in the plane square to the axis.
    fn local(&self, p: Point3) -> [f64; 2] {
        let d = p - self.o;
        [d.dot(self.x), d.dot(self.y)]
    }

    /// The angles of the points where the annular sector about `centre` (radii `[lo, hi]`, from
    /// the unit `start` turned by `sweep` about the unit `axis`) and the disc meet, at least
    /// one at each extreme of the angle over their common part: that part's boundary is the
    /// sector's arcs and radial sides within the disc, and the disc's circle within the
    /// sector. On a side (a segment) and on the circle the angle moves one way, so its extremes
    /// are their ends; on an arc they are its ends and where a line from the origin touches it.
    fn meets_turn(
        &self,
        centre: Point3,
        start: Vec3,
        axis: Vec3,
        sweep: f64,
        [lo, hi]: [f64; 2],
        tol: f64,
    ) -> Vec<f64> {
        let c = self.local(centre);
        let [sx, sy] = [start.dot(self.x), start.dot(self.y)];
        let a0 = fmath::atan2(sy, sx);
        // the turn about the axis runs anticlockwise in the plane where the axis is the frame's z
        let up = if axis.dot(self.x.cross(self.y)) < 0.0 {
            -1.0
        } else {
            1.0
        };
        let (sign, span) = if sweep < 0.0 {
            (-up, -sweep)
        } else {
            (up, sweep)
        };
        let whole = span >= TAU;
        let within = |b: f64| whole || (sign * (b - a0)).rem_euclid(TAU) <= span;
        let at = |rho: f64, b: f64| {
            let (s, co) = fmath::sin_cos(b);
            [c[0] + rho * co, c[1] + rho * s]
        };
        let r = self.radius + tol;
        let inside = |p: [f64; 2]| p[0] * p[0] + p[1] * p[1] <= r * r;
        let mut pts: Vec<[f64; 2]> = Vec::new();
        let d = (c[0] * c[0] + c[1] * c[1]).sqrt();
        let gamma = fmath::atan2(c[1], c[0]);
        for rho in [lo, hi] {
            // the arc's ends; where the circle `r` crosses it (`|c + rho u| = r`: the angle
            // about `c` at `gamma +- acos(-k)`); where a line from the origin touches it
            // (`(p - c) . p = 0`: at `gamma + pi +- acos(rho / d)`)
            let mut bs: Vec<f64> = Vec::new();
            if !whole {
                bs.extend([a0, a0 + sign * span]);
            }
            if d > 0.0 && rho > 0.0 {
                let k = (rho * rho + d * d - r * r) / (2.0 * rho * d);
                if k.abs() <= 1.0 {
                    let w = fmath::acos(-k);
                    bs.extend([gamma - w, gamma + w]);
                }
                if rho < d {
                    let w = fmath::acos(rho / d);
                    bs.extend([gamma + PI - w, gamma + PI + w]);
                }
            }
            pts.extend(bs.into_iter().filter(|&b| within(b)).map(|b| at(rho, b)));
        }
        if !whole {
            // the radial sides, where the circle crosses them
            for b in [a0, a0 + sign * span] {
                pts.extend(crossings(at(lo, b), at(hi, b), r).into_iter().flatten());
            }
        }
        angles(pts.into_iter().filter(|&p| inside(p)))
    }

    /// The angles where the convex hull of `pts` and the disc meet, the extremes among them:
    /// the points within the disc and where the circle crosses a segment between two points
    /// (every side of the hull is one; the others lie within it).
    fn meets_hull(&self, pts: &[Point3], tol: f64) -> Vec<f64> {
        let r = self.radius + tol;
        let q: Vec<[f64; 2]> = pts.iter().map(|&p| self.local(p)).collect();
        let mut out: Vec<[f64; 2]> = q
            .iter()
            .copied()
            .filter(|p| p[0] * p[0] + p[1] * p[1] <= r * r)
            .collect();
        for (i, &a) in q.iter().enumerate() {
            for &b in q.iter().skip(i + 1) {
                out.extend(crossings(a, b, r).into_iter().flatten());
            }
        }
        angles(out.into_iter())
    }

    /// Whether the face covers the least arc that holds every angle of `angles` (none: the
    /// region misses the solid). An arc of half a turn or more needs a face all round.
    fn holds(&self, angles: &[f64], tol: f64) -> bool {
        let mut a: Vec<f64> = angles.iter().map(|x| x.rem_euclid(TAU)).collect();
        a.sort_by(f64::total_cmp);
        let (Some(&first), Some(&last)) = (a.first(), a.last()) else {
            return true;
        };
        // the widest gap between neighbours (the last back round to the first) is left out
        let (mut gap, mut start) = (first + TAU - last, first);
        for w in a.windows(2) {
            if let [p, n] = *w
                && n - p > gap
            {
                (gap, start) = (n - p, n);
            }
        }
        let width = TAU - gap;
        let slack = tol / self.radius;
        if self.to - self.from >= TAU - slack {
            return true;
        }
        if width >= PI {
            return false;
        }
        // the arc's start in the face's turn
        let s = self.from + (start - self.from + slack).rem_euclid(TAU) - slack;
        s + width <= self.to + slack
    }
}

/// Where the circle of radius `r` about the origin crosses the segment from `a` to `b`.
fn crossings(a: [f64; 2], b: [f64; 2], r: f64) -> [Option<[f64; 2]>; 2] {
    let d = [b[0] - a[0], b[1] - a[1]];
    let qa = d[0] * d[0] + d[1] * d[1];
    let qb = 2.0 * (a[0] * d[0] + a[1] * d[1]);
    let qc = a[0] * a[0] + a[1] * a[1] - r * r;
    let disc = qb * qb - 4.0 * qa * qc;
    if !(qa > 0.0 && disc >= 0.0) {
        return [None, None];
    }
    let sq = disc.sqrt();
    [(-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)].map(|t| {
        (0.0..=1.0)
            .contains(&t)
            .then(|| [a[0] + t * d[0], a[1] + t * d[1]])
    })
}

/// The angles of `pts` about the origin.
fn angles(pts: impl Iterator<Item = [f64; 2]>) -> Vec<f64> {
    pts.map(|p| fmath::atan2(p[1], p[0])).collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::Line;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cone, Sphere, Torus};

    use super::*;

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    /// How far a point is out of each kind, against its chord: a point is in the solid where its
    /// line is there, and the step out is no longer than the way along any line.
    #[test]
    fn a_point_is_out_of_a_solid_as_its_chord_says() {
        let (foot, centre) = (Point3::new(0.3, -0.2, 0.1), Point3::new(-0.1, 0.4, 0.2));
        let axis = unit(Vec3::new(0.2, -0.1, 1.0)).unwrap();
        let toward = unit(axis.cross(Vec3::new(0.0, 1.0, 0.3))).unwrap();
        let solids = [
            EndSolid::Cylinder {
                foot,
                axis,
                radius: 1.5,
            },
            EndSolid::Cone {
                apex: foot,
                axis,
                slope: 0.7,
            },
            EndSolid::Sphere {
                centre,
                radius: 1.8,
            },
            EndSolid::Torus {
                centre,
                axis,
                major: 1.2,
                minor: 0.6,
            },
            EndSolid::Slab {
                foot,
                axis,
                radius: 1.1,
                toward,
            },
        ];
        let d = unit(Vec3::new(0.8, 0.5, -0.2)).unwrap();
        for solid in solids {
            let (mut inside, mut outside) = (0, 0);
            for i in 0..1331 {
                let at = |k: i32| f64::from(i / k % 11) * 0.6 - 2.97;
                let p = Point3::new(at(1), at(11), at(121));
                let off = solid.off_along(p, d).unwrap();
                match solid.chord(p, d) {
                    Some([lo, hi]) if lo < 0.0 && hi > 0.0 => {
                        inside += 1;
                        assert!(
                            off < 1e-12 && -off <= hi.min(-lo) + 1e-12,
                            "{solid:?} {p:?}"
                        );
                    }
                    Some([lo, hi]) => {
                        outside += 1;
                        assert!(
                            off > -1e-12 && off <= lo.max(-hi) + 1e-12,
                            "{solid:?} {p:?}"
                        );
                    }
                    None => {
                        outside += 1;
                        assert!(off > -1e-12, "{solid:?} {p:?}");
                    }
                }
            }
            assert!(inside > 20 && outside > 20, "{solid:?}");
        }
    }

    /// Each kind's chord against its closed form: a ball's through its centre is its
    /// diameter, a cylinder's square to its axis at offset `h` is `2 sqrt(R^2 - h^2)`, a
    /// cone's along its axis at offset 1 runs from height `1 / k` for ever, and across it at
    /// height `z` spans `2 k z`.
    #[test]
    fn chords_are_the_closed_forms() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let ball = EndSolid::Sphere {
            centre: o,
            radius: 3.0,
        };
        let [lo, hi] = ball.chord(Point3::new(-10.0, 0.0, 0.0), x).unwrap();
        assert!(near(lo, 7.0) && near(hi, 13.0), "{lo} {hi}");
        assert!(ball.chord(Point3::new(-10.0, 3.0, 0.0), x).is_none());
        let cyl = EndSolid::Cylinder {
            foot: o,
            axis: z,
            radius: 5.0,
        };
        let [lo, hi] = cyl.chord(Point3::new(-10.0, 3.0, 7.0), x).unwrap();
        assert!(near(hi - lo, 8.0), "{lo} {hi}");
        let cone = EndSolid::Cone {
            apex: o,
            axis: z,
            slope: 0.5,
        };
        let [lo, hi] = cone.chord(Point3::new(1.0, 0.0, -2.0), z).unwrap();
        assert!(near(lo, 4.0) && hi == f64::INFINITY, "{lo} {hi}");
        // run down the axis: the face's nappe lies behind
        let [lo, hi] = cone.chord(Point3::new(1.0, 0.0, -2.0), -z).unwrap();
        assert!(lo == f64::NEG_INFINITY && near(hi, -4.0), "{lo} {hi}");
        let [lo, hi] = cone.chord(Point3::new(-10.0, 0.0, 4.0), x).unwrap();
        assert!(near(lo, 8.0) && near(hi, 12.0), "{lo} {hi}");
        assert!(cone.chord(Point3::new(-10.0, 0.0, -4.0), x).is_none());
    }

    /// The line through `at` along `d` itself ([`line_touches`]).
    fn touched(s: &Surface, at: Point3, d: Vec3, tol: f64) -> bool {
        line_touches(s, at, ivls(d), tol)
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn upright(o: Point3) -> Frame {
        Frame::new(o, Vec3::Z, Vec3::X).unwrap()
    }

    fn cylinder(foot: Point3, r: f64) -> Surface {
        Surface::Cylinder(Cylinder::new(upright(foot), mm(r), Sense::Forward).unwrap())
    }

    fn ball(centre: Point3, r: f64) -> Surface {
        Surface::Sphere(Sphere::new(upright(centre), mm(r), Sense::Forward).unwrap())
    }

    fn cone(f: Frame, r: f64, half_angle: f64) -> Surface {
        Surface::Cone(Cone::new(f, mm(r), half_angle, Sense::Forward).unwrap())
    }

    fn torus(major: f64, minor: f64) -> Surface {
        Surface::Torus(Torus::new(Frame::WORLD, mm(major), mm(minor), Sense::Forward).unwrap())
    }

    /// A line leaning by `t` from the tangent at a point of a circle of radius `r` goes
    /// `r (1 - cos t)` deep into it, on a cone's circle less by the cosine of the cone's half
    /// angle. It touches the solid up to that depth, leaning in or out.
    #[test]
    fn a_line_touches_a_solid_it_goes_no_deeper_into_than_the_length_given() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
        let radius = 3.0;
        let cylinder = cylinder(o, radius);
        let sphere = ball(o, radius);
        let cone = cone(Frame::WORLD, 0.0, fmath::atan(0.75));
        let torus = torus(7.0, radius);
        for (solid, at, along, share) in [
            (cylinder, o + x * radius, y, 1.0),
            (sphere, o + x * radius, y, 1.0),
            (cone, o + x * radius + z * 4.0, y, 0.8),
            (torus, o + x * (7.0 + radius), z, 1.0),
        ] {
            for t in [0.0, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2, 0.5] {
                let half = fmath::sin(0.5 * t);
                let deep = share * radius * 2.0 * half * half;
                for t in [t, -t] {
                    let d = along * fmath::cos(t) + x * fmath::sin(t);
                    assert!(
                        touched(&solid, at, d, 1.001 * deep + 1e-12),
                        "{solid:?} {t}"
                    );
                    assert!(
                        deep < 1e-9 || !touched(&solid, at, d, 0.999 * deep),
                        "{solid:?} {t}"
                    );
                }
            }
        }
    }

    /// The reviewer's lines on row `PF9554`: a chord's middle is not where a line is deepest in a
    /// torus's tube or a cone, a point far out is rounded, and a line with no chord told may
    /// run inside. None is a touch at the resolution.
    #[test]
    fn a_line_that_goes_deep_past_its_chords_middle_or_far_out_is_no_touch() {
        let tol = 5e-6;
        let o = Point3::new(0.0, 0.0, 0.0);
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
        let torus = torus(7.0, 3.0);
        // through the tube on both sides of the axis: 3 deep at t = -3
        assert!(!touched(&torus, o + x * 10.0, x, tol));
        // its flat top, along the core circle and out from the axis
        assert!(touched(&torus, o + x * 7.0 + z * 3.0, y, tol));
        assert!(touched(&torus, o + x * 7.0 + z * 3.0, x, tol));
        assert!(!touched(
            &torus,
            o + x * 7.0 + z * 3.0,
            unit(x - z * 1e-2).unwrap(),
            tol
        ));

        let slope_one = cone(Frame::WORLD, 0.0, 0.25 * PI);
        for r in [4e-5, 8e-5] {
            let lean = x * 0.8 + z * 0.6;
            assert!(
                !touched(&slope_one, Point3::new(r, 0.0, r), lean, tol),
                "{r}"
            );
        }
        // up from a ruling, along the one across the axis from it: inside from there on, no chord
        let ruling = unit(x + z).unwrap();
        let solid = EndSolid::Cone {
            apex: o,
            axis: z,
            slope: 1.0,
        };
        assert!(solid.chord(Point3::new(-3.0, 0.0, 3.0), ruling).is_none());
        assert!(!touched(
            &slope_one,
            Point3::new(-3.0, 0.0, 3.0),
            ruling,
            tol
        ));

        for (a, tol) in [(0.00184_f64, 5e-6), (0.0026, 1e-5)] {
            let d = x * a + y * (1.0 - a * a).sqrt();
            for h in [0.0, 1e5, fmath::powi(2.0, 33), fmath::powi(2.0, 34)] {
                let (c, at) = (Point3::new(h, 0.0, 0.0), Point3::new(h + 3.0, 0.0, 0.0));
                let radius = 3.0;
                for solid in [cylinder(c, radius), ball(c, radius)] {
                    assert!(!touched(&solid, at, d, tol), "{h} {a}");
                    // the deepest point is 3 (1 - sqrt(1 - a^2)) in
                    assert!(touched(&solid, at, d, 1.02 * tol), "{h} {a}");
                }
            }
        }
    }

    /// A cone is read from its own frame: its apex, worked out in the world, is rounded far
    /// out, and a line `r (1 - sqrt(1 - a^2)) / sqrt(1 + k^2)` deep, 5.1336e-6 here, passed as
    /// a touch at 2^33 (review of row `PF9554`). The offsets are whole on the grid there, so
    /// each line is the same one at every placement.
    #[test]
    fn a_cones_touch_is_the_same_far_out() {
        let far = [0.0, fmath::powi(2.0, 33), fmath::powi(2.0, 34)];
        let (r, a) = (3.000_000_4, 0.0022_f64);
        let b = (1.0 - a * a).sqrt();
        for h in far {
            let s = cone(upright(Point3::new(0.0, 0.0, h)), r, 0.25 * PI);
            let at = Point3::new(r, 0.0, h);
            assert!(!touched(&s, at, Vec3::X * a + Vec3::Y * b, 5e-6), "{h}");
            assert!(touched(&s, at, Vec3::X * a + Vec3::Y * b, 5.2e-6), "{h}");
            assert!(touched(&s, at, Vec3::Y, 5e-6), "{h}");
        }
        // turned, opening along its axis and against it, the point off the frame's plane
        for half_angle in [0.5_f64, -0.5] {
            for h in far {
                let origin = Point3::new(h, -h, h);
                let f = Frame::new(origin, Vec3::new(1.0, 2.0, 3.0), Vec3::X).unwrap();
                let (w, z) = (Vec3::new(3.0, -1.5, 0.25), f.z().as_vec());
                let out = w - z * w.dot(z);
                let (k, rho) = (fmath::tan(half_angle), out.length());
                let s = cone(f, rho - k * w.dot(z), half_angle);
                let u = unit(out).unwrap();
                let d = u * a + z.cross(u) * b;
                let deep = rho * (1.0 - b) / (1.0 + k * k).sqrt();
                for d in [d, -d] {
                    assert!(!touched(&s, origin + w, d, 0.98 * deep), "{half_angle} {h}");
                    assert!(touched(&s, origin + w, d, 1.02 * deep), "{half_angle} {h}");
                }
                assert!(
                    touched(&s, origin + w, z.cross(u), 1e-9),
                    "{half_angle} {h}"
                );
            }
        }
    }

    /// A ring is read alike whatever the length of the line's direction (review 1322T): from the
    /// outermost point of one of radii 7 and 3 a line that leans in by `a` goes `10 (1 - sqrt(1 - a^2))`
    /// deep.
    #[test]
    fn a_rings_touch_is_the_same_at_every_length_of_the_direction() {
        let ring = Torus::new(
            Frame::WORLD,
            Length::from_mm(7.0),
            Length::from_mm(3.0),
            Sense::Forward,
        );
        let (s, at) = (Surface::Torus(ring.unwrap()), Point3::new(10.0, 0.0, 0.0));
        let a = 0.0022_f64;
        let b = (1.0 - a * a).sqrt();
        let deep = 10.0 * (1.0 - b);
        for long in [fmath::powi(2.0, -20), 0.3, 1.0, 7.0, fmath::powi(2.0, 20)] {
            for d in [long, -long] {
                let lean = ivls((Vec3::Y * b - Vec3::X * a) * d);
                assert!(!line_touches(&s, at, lean, 0.98 * deep), "{d}");
                assert!(line_touches(&s, at, lean, 1.02 * deep), "{d}");
                assert!(line_touches(&s, at, ivls(Vec3::Y * d), 1e-9), "{d}");
            }
        }
    }

    /// A NURBS edge of degree 1 is read by its stored poles. At 2^33 its ends evaluated are
    /// rounded, and the direction between them reads 4.88e-6 and 4.99986e-6 deep for lines
    /// that go 5.1333e-6 and 5.00015e-6 in: within 5e-6 it is no touch (review of row
    /// `PF9554`).
    #[test]
    fn a_weighted_straight_edge_is_read_by_its_stored_poles() {
        let h = fmath::powi(2.0, 33);
        let s = cone(upright(Point3::new(h, 0.0, 0.0)), 3.0, 0.25 * PI);
        let at = Point3::new(h + 3.0, 0.0, 0.0);
        let edge = |n: f64, y: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let far = [at.x - n * fmath::powi(2.0, -19), y, 0.0];
            let poles = vec![[at.x, 0.0, 0.0], far];
            Curve::Nurbs(
                NurbsCurve::new(knots, poles, Some(vec![1.0, 1.5]))
                    .unwrap()
                    .into(),
            )
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for (n, y) in [(13.0, 0.01156), (11385.0, 10.00165)] {
            let leaning = edge(n, y);
            let (_, d) = leaning.line_within(over, 5e-6).unwrap();
            assert!(touched(&s, at, d, 5e-6), "{n}: the evaluated ends");
            assert!(!edge_touches(&s, at, &leaning, 5e-6), "{n}");
            assert!(edge_touches(&s, at, &leaning, 5.2e-6), "{n}");
            assert!(edge_touches(&s, at, &edge(0.0, y), 1e-9), "{n}");
        }
    }

    /// How far an edge bows off its line, and how far the vertex stands beside it, count
    /// against the length it may go in. A line 4e-6 deep in a cylinder of radius 3 is a touch
    /// at 5e-6; bowed by 3e-6, or its line 3e-6 beside the vertex, it is not shown to be one.
    #[test]
    fn an_edge_off_its_line_has_that_much_less_room() {
        let s = cylinder(Point3::new(0.0, 0.0, 0.0), 3.0);
        let at = Point3::new(3.0, 0.0, 0.0);
        let lean = (2.0 * 4e-6 / 3.0_f64).sqrt();
        let bowed = |lean: f64, bow: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let poles = vec![
                [3.0, 0.0, 0.0],
                [3.0 + lean + bow, 1.0, 0.0],
                [3.0 + 2.0 * lean, 2.0, 0.0],
            ];
            Curve::Nurbs(NurbsCurve::new(knots, poles, None).unwrap().into())
        };
        assert!(edge_touches(&s, at, &bowed(lean, 0.0), 5e-6));
        assert!(!edge_touches(&s, at, &bowed(lean, 3e-6), 5e-6));
        assert!(edge_touches(&s, at, &bowed(0.0, 3e-6), 5e-6));
        let beside = |x: f64| {
            let line = Line::new(Point3::new(3.0 + x, -7.0, 0.0), Vec3::Y * 2.0);
            Curve::Line(line.unwrap())
        };
        assert!(edge_touches(&s, at, &beside(0.0), 1e-9));
        assert!(edge_touches(&s, at, &beside(3e-6), 5e-6));
        assert!(!edge_touches(&s, at, &beside(6e-6), 5e-6));
    }

    /// A ball's end wall: an edge running out of the ball is cut less it, the plane within
    /// every hull line's chord; one running in is kept inside it, the plane past its reach.
    #[test]
    fn the_end_plane_lies_where_the_surface_ends_every_line() {
        let s = Surface::Sphere(
            Sphere::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap(),
        );
        let at = Point3::new(10.0, 0.0, 0.0);
        let hull = [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let out = Vec3::new(1.0, 0.0, 0.0);
        let (w, t) = EndWall::cut(&s, at, out, hull).unwrap();
        assert!(!w.inside);
        for q in hull {
            let [lo, hi] = w.solid.chord(at + q, out).unwrap();
            assert!(lo < t && t < hi, "{lo} {t} {hi}");
        }
        assert!(w.holds(at + out * 5.0, out));
        let (w, t) = EndWall::cut(&s, at, -out, hull).unwrap();
        assert!(w.inside);
        assert!(t <= -20.0, "{t}");
        assert!(w.holds(at - out * 5.0, out));
        assert!(!w.holds(at - out * 25.0, out));
        // a section wider than the ball: the far corner's line misses it
        let wide = [hull[0], Vec3::new(0.0, 12.0, 0.0), hull[2], hull[2]];
        assert!(EndWall::cut(&s, at, out, wide).is_none());
    }
    /// A torus's hull's chords against their closed forms (core radius 100, tube 30, about
    /// `z`): along `x` in the core plane from outside, across the whole hull, `2 (R + r)`;
    /// along `x` at height `h`, `2 (R + sqrt(r^2 - h^2))`; up the axis's parallel through the
    /// tube's outer half at `R + r / 2`, the tube's chord `2 sqrt(r^2 - r^2 / 4)`; through the
    /// inner half at `R - r / 2` or over the hole, between the caps, `2 r`. And where the hull
    /// is the tube: points at `R` or more from the axis, not a set the axis passes through or
    /// one reaching into the inner half.
    #[test]
    fn a_torus_hull_s_chords_are_the_closed_forms() {
        let (big, r) = (100.0, 30.0);
        let t = EndSolid::Torus {
            centre: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            major: big,
            minor: r,
        };
        let x = Vec3::new(-1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let [lo, hi] = t.chord(Point3::new(big + r + 10.0, 0.0, 0.0), x).unwrap();
        assert!(
            near(lo, 10.0) && near(hi, 10.0 + 2.0 * (big + r)),
            "{lo} {hi}"
        );
        let h = 18.0;
        let [lo, hi] = t.chord(Point3::new(200.0, 0.0, h), x).unwrap();
        let half = big + (r * r - h * h).sqrt();
        assert!(
            near(lo, 200.0 - half) && near(hi, 200.0 + half),
            "{lo} {hi}"
        );
        let [lo, hi] = t.chord(Point3::new(big + 0.5 * r, 0.0, -50.0), z).unwrap();
        let tube = (r * r - 0.25 * r * r).sqrt();
        assert!(near(lo, 50.0 - tube) && near(hi, 50.0 + tube), "{lo} {hi}");
        for rho in [big - 0.5 * r, 10.0] {
            let [lo, hi] = t.chord(Point3::new(0.0, rho, -50.0), z).unwrap();
            assert!(near(lo, 50.0 - r) && near(hi, 50.0 + r), "{rho}: {lo} {hi}");
        }
        assert!(t.chord(Point3::new(0.0, 0.0, r + 1.0), x).is_none());
        let p = |x: f64, y: f64| Point3::new(x, y, 5.0);
        assert!(t.within(&[p(big, 0.0), p(big + 20.0, 10.0), p(big + 5.0, -30.0)]));
        assert!(!t.within(&[p(big - 1.0, 0.0), p(big + 20.0, 0.0)]));
        assert!(!t.within(&[p(-big - 10.0, 0.0), p(big + 10.0, 0.0)]));
        let ball = EndSolid::Sphere {
            centre: Point3::new(0.0, 0.0, 0.0),
            radius: 1.0,
        };
        assert!(ball.within(&[p(0.0, 0.0)]));
    }
}
