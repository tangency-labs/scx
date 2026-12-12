// Written for solidcorex. Apache-2.0.
//! The faces of a loft's skin (research 75 §4, task MK10; sheets, `PF123`): the skin cut at
//! parameters along its sections and across them, one face per cell, with the edges between
//! the faces shared and every pcurve an iso-line. A solid's walls and a lofted sheet are both
//! written here.
//!
//! A sheet's flat walls are planes: a cell whose control points all lie within the zone of one
//! plane, so the wall does too (its weights are positive, and it is in their hull). An edge
//! between flat walls only, or at the rim of one, whose control points run one way along their
//! chord is a line; any other edge is the skin's iso-line.
//!
//! A skin solid's flat walls are planes too ([`Flat::Solid`], the pin's `flat_walls_as_planes`,
//! WR-782): a loft through three or more sections whose corners line up, or with lines beside
//! arcs, has trapezoids that the skin writes as bilinear, quadratic or cubic patches. There a
//! wall that is not flat, closes on itself, has a side that is one point, or whose sides cross
//! stays its piece of the skin, as the pin leaves such a wall its B-spline: the solid's
//! walls are decided, never refused, here.

use std::sync::Arc;

use scx_brep::{
    Brep, EdgeId, EdgeUse, FaceId, FinishCause, LoopRecord, OrientationCause, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::face_nurbs::face_surface;

/// A skin, `u` along its sections and `v` across them, and where it is cut into faces.
pub(super) struct Grid<'a> {
    pub(super) skin: &'a NurbsSurface<3>,
    /// The columns' bounds in `u`, the domain's ends among them.
    pub(super) us: &'a [f64],
    /// The bands' bounds in `v`, the domain's ends among them.
    pub(super) vs: &'a [f64],
    /// The sections are closed: the last column runs on into the first.
    pub(super) round: bool,
    /// The last section is the first: the last band runs on into the first.
    pub(super) across: bool,
    /// Where `across`, the columns the last row is on from the first: the last row's column
    /// `j` is the first row's column `j + shift` (round the sections), the same curve on the
    /// parameters `us[j + shift] - us[j]` on (a closed sweep whose last section is its first
    /// started at another joint, [`loft_joined`](super::sheet)). 0 for a last row that is the
    /// first as it is.
    pub(super) shift: usize,
    /// The sides that are points.
    pub(super) points: Points,
    /// Which walls are planes ([`Flat`]).
    pub(super) flat: Flat,
}

/// Which of a [`Grid`]'s walls are written as planes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Flat {
    /// Every wall its piece of the skin.
    Skin,
    /// A sheet's: a wall flat within the zone (mm) is its plane, and an edge straight within
    /// it a line; a side that is one point where none is declared is
    /// [`LoftRefusal::SectionsMeet`], a flat wall whose sides cross or that has no area
    /// [`LoftRefusal::Folded`].
    Sheet(f64),
    /// A skin solid's: as [`Flat::Sheet`], but a wall that would be refused there stays its
    /// piece of the skin (the pin's `flat_walls_as_planes` leaves a wall with no clear side its
    /// B-spline). Where the sections share a curve (PF3059), its wall, whole columns of the
    /// grid, collapses onto it ([`Cells::gone`]); a wall with no area that only touches a
    /// point the sections share is [`LoftRefusal::Folded`] (the sections run along each other
    /// there, and the wall is no face of a solid), as is a wall collapsed in some bands of its
    /// column only.
    Solid(f64),
}

/// The sides of a skin that are collapsed on a point, and the point: its first and last row
/// (across), an open skin's first and last column, and the inner columns where every section
/// passes through one point (`inner`: each an index into the grid's `us` and the point; index 0
/// of a closed skin is its seam). The pin's skin splits the sheet at such a column, its faces
/// there meeting at the one vertex (PF946).
pub(super) struct Points {
    pub(super) rows: [Option<Point3>; 2],
    pub(super) columns: [Option<Point3>; 2],
    pub(super) inner: Vec<(usize, Point3)>,
}

/// A [`Grid`]'s faces, and the edges along its first and last row.
pub(super) struct Cells {
    /// Column after column, each from the first band to the last.
    pub(super) faces: Vec<FaceId>,
    /// The first row's edges and the last's (none at a tip, and none for the last when it is
    /// the first), column after column. A collapsed column's edge is in both.
    pub(super) rows: [Vec<EdgeId>; 2],
    /// The columns collapsed onto the curve their sections share ([`Flat::Solid`], PF3059),
    /// each with the edge of its rows, which the caps share: they have no faces, and are left
    /// out of `faces`.
    pub(super) gone: Vec<(usize, EdgeId)>,
}

/// A plane cap on a skin's first or last row: a point of its plane, its normal out of the
/// solid, and the plane's `x` (a direction in it, not along the normal).
#[derive(Debug, Clone, Copy)]
pub(super) struct Cap {
    pub(super) origin: Point3,
    pub(super) out: Vec3,
    pub(super) x: Vec3,
}

/// The plane face of `cap` on the first row (`last` false) or the last, bounded by `rings`:
/// each one loop's row edges, column after column as [`Cells::rows`] gives them, the outer
/// loop first. The first row's edges run against the cap's outward normal, so they are taken
/// reversed and backwards; the last row's run with it. A hole, wound the other way round,
/// bounds the cap from inside. The one cap writer of the lofts' solids (PF1202).
pub(super) fn cap_face(
    asm: &mut Assembly<'_>,
    cap: Cap,
    last: bool,
    rings: &[&[EdgeId]],
) -> Result<FaceId, MakeError> {
    let frame =
        Frame::new(cap.origin, cap.out, cap.x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let rings: Vec<Vec<(EdgeId, Sense)>> = rings
        .iter()
        .map(|edges| {
            if last {
                edges.iter().map(|&e| (e, Sense::Forward)).collect()
            } else {
                edges.iter().rev().map(|&e| (e, Sense::Reversed)).collect()
            }
        })
        .collect();
    asm.face(Surface::Plane(Plane::new(frame)), &rings)
}

/// `asm` finished as a loft's solid: a body whose faces finish facing in is the loft turned
/// inside out ([`LoftRefusal::InsideOut`]).
pub(super) fn finish_solid(asm: Assembly<'_>) -> Result<Brep, MakeError> {
    asm.finish().map_err(|e| match e {
        MakeError::Defect(Defect::Finish(FinishCause::Orientation(OrientationCause::Inward {
            ..
        }))) => LoftError::Refused(LoftRefusal::InsideOut).into(),
        e => e,
    })
}

const fn bad() -> MakeError {
    MakeError::Loft(LoftError::Defect(LoftDefect::Matching))
}

fn span(a: f64, b: f64) -> Result<Extent1d, MakeError> {
    Extent1d::new(a, b).ok_or(MakeError::Defect(Defect::Interval))
}

fn line(o: Point2, d: Vec2, interval: Extent1d) -> Result<UseGeom, MakeError> {
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(Line2::new(o, d)?),
        interval,
    })
}

/// One cell of the grid: its piece of the skin and, when it is flat, its plane.
struct Wall {
    skin: NurbsSurface<3>,
    plane: Option<Plane>,
    /// The sides that run straight, in the order `v0`, `u1`, `v1`, `u0`.
    straight: [bool; 4],
    /// A solid's wall whose rows are one curve (PF3059): every line of its net across the
    /// sections is one point within the zone, so the wall is within the zone of its first row
    /// (its weights are positive, and it is in their hull). It has no face; its rows are one
    /// edge, which the caps on either side share.
    collapsed: bool,
}

impl Grid<'_> {
    /// Writes the faces into `asm`.
    ///
    /// The order the entities are made in: the vertices of the sides that are points; each
    /// column's vertices by level; each column's edges along the rows by level and then across
    /// by band (an open skin's last column across after them); and the faces.
    pub(super) fn write(&self, asm: &mut Assembly<'_>) -> Result<Cells, MakeError> {
        let (n, bands) = (
            self.us.len().saturating_sub(1),
            self.vs.len().saturating_sub(1),
        );
        if n == 0 || bands == 0 {
            return Err(bad());
        }
        let walls = self.walls()?;
        let wall = |j: usize, i: usize| walls.get(j * bands + i).ok_or(bad());
        let failed = |e| MakeError::from(LoftError::from(e));
        let mut at = |p: Option<Point3>| p.map(|p| asm.vertex(p)).transpose();
        let [low, high] = self.points.rows;
        let [left, right] = self.points.columns;
        let row_points = [at(low)?, at(high)?];
        // Each column line's vertex where it is a point: an open skin's ends, and the joints
        // where the sections meet (a closed skin's seam is its first line and its last).
        let mut column_points = vec![None; n + 1];
        if let Some(first) = column_points.first_mut() {
            *first = at(left)?;
        }
        if let Some(last) = column_points.last_mut() {
            *last = at(right)?;
        }
        for &(j, p) in &self.points.inner {
            let v = at(Some(p))?;
            *column_points.get_mut(j).ok_or(bad())? = v;
            if j == 0 && self.round {
                *column_points.last_mut().ok_or(bad())? = v;
            }
        }
        let row_point = |i: usize| match i {
            0 => row_points[0],
            i if i == bands => row_points[1],
            _ => None,
        };
        let column_point = |j: usize| column_points.get(j).copied().flatten();
        let levels = if self.across { bands } else { bands + 1 };
        let rows = self
            .vs
            .iter()
            .enumerate()
            .take(levels)
            .map(|(i, &v)| match row_point(i) {
                Some(_) => Ok(None),
                None => self.skin.iso(ParamAxis::V, v).map(|c| Some(Arc::new(c))),
            })
            .collect::<Result<Vec<_>, _>>()
            .map_err(failed)?;
        let lines = if self.round { n } else { n + 1 };
        let mut corners: Vec<Vec<VertexId>> = Vec::with_capacity(lines);
        for (j, &u) in self.us.iter().enumerate().take(lines) {
            let side = if j == n {
                Approach::Below
            } else {
                Approach::Above
            };
            let mut column = Vec::with_capacity(levels);
            for (i, row) in rows.iter().enumerate() {
                column.push(match (row_point(i).or_else(|| column_point(j)), row) {
                    (Some(v), _) => v,
                    (None, Some(row)) => asm.vertex(point(row, u, side)?)?,
                    (None, None) => return Err(bad()),
                });
            }
            corners.push(column);
        }
        let shift = if self.across { self.shift } else { 0 };
        // The last row of a skin closed across is the first, `shift` columns on.
        let on = |j: usize, i: usize| {
            if self.across && i == bands {
                (j + shift, 0)
            } else {
                (j, i)
            }
        };
        let corner = |j: usize, i: usize| {
            let (j, i) = on(j, i);
            let column = corners.get(j % lines).ok_or(bad())?;
            column.get(i % levels).copied().ok_or(bad())
        };
        // The edge is straight, and no wall it bounds is on the skin.
        let is_line = |beside: [Option<(usize, usize, usize)>; 2]| {
            beside.into_iter().flatten().all(|(j, i, side)| {
                walls.get(j * bands + i).is_some_and(|w| {
                    (w.plane.is_some() || w.collapsed)
                        && w.straight.get(side).copied().unwrap_or(false)
                })
            })
        };
        let mut along: Vec<Vec<Option<EdgeId>>> = vec![Vec::with_capacity(n); levels];
        let mut across: Vec<Vec<Option<EdgeId>>> = Vec::with_capacity(lines);
        let mut gone = Vec::new();
        for (j, &u) in self.us.iter().enumerate().take(lines) {
            if let Some(&next) = self.us.get(j + 1) {
                let on = span(u, next)?;
                // A collapsed column's rows are its first row's edge.
                let collapsed = walls.get(j * bands).is_some_and(|w| w.collapsed);
                let mut first: Option<EdgeId> = None;
                for (i, (row, made)) in rows.iter().zip(&mut along).enumerate() {
                    let Some(row) = row else {
                        made.push(None);
                        continue;
                    };
                    if let (true, Some(e)) = (collapsed, first) {
                        made.push(Some(e));
                        continue;
                    }
                    let ends = [corner(j, i)?, corner(j + 1, i)?];
                    let below = match i.checked_sub(1) {
                        None if self.across => Some(((j + n - shift % n) % n, bands - 1)),
                        below => below.map(|i| (j, i)),
                    };
                    let below = below.map(|(j, i)| (j, i, 2));
                    let above = (i < bands).then_some((j, i, 0));
                    let curve = if is_line([below, above]) {
                        straight_between(asm, ends)?
                    } else {
                        (Curve::Nurbs(Arc::clone(row)), on)
                    };
                    let e = asm.edge(curve.0, curve.1, ends)?;
                    if collapsed && first.is_none() {
                        gone.push((j, e));
                    }
                    first = first.or(Some(e));
                    made.push(Some(e));
                }
            }
            if column_point(j).is_some() {
                across.push(vec![None; bands]);
                continue;
            }
            let column = Arc::new(self.skin.iso(ParamAxis::U, u).map_err(failed)?);
            let mut made = Vec::with_capacity(bands);
            for (i, w) in self.vs.windows(2).enumerate() {
                let &[a, b] = w else { return Err(bad()) };
                let ends = [corner(j, i)?, corner(j, i + 1)?];
                let before = match j.checked_sub(1) {
                    None if self.round => Some(n - 1),
                    before => before,
                };
                let curve = if is_line([before.map(|j| (j, i, 1)), (j < n).then_some((j, i, 3))]) {
                    straight_between(asm, ends)?
                } else {
                    (Curve::Nurbs(Arc::clone(&column)), span(a, b)?)
                };
                made.push(Some(asm.edge(curve.0, curve.1, ends)?));
            }
            across.push(made);
        }
        let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        let mut faces = Vec::with_capacity(n * bands);
        for (j, u) in self.us.windows(2).enumerate() {
            for (i, v) in self.vs.windows(2).enumerate() {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    return Err(bad());
                };
                let wall = wall(j, i)?;
                if wall.collapsed {
                    continue;
                }
                let row = |i: usize| {
                    let (j, i) = on(j, i);
                    let made = along.get(i % levels).ok_or(bad())?;
                    made.get(j % n).copied().ok_or(bad())
                };
                // The last row's edge is the first row's `shift` columns on: its pcurve runs
                // on that edge's parameters, `u - u0` along from it.
                let (top, from) = if i + 1 == bands && shift != 0 {
                    let a = *self.us.get((j + shift) % n).ok_or(bad())?;
                    (Point2::new(u0 - a, v1), (a, a + (u1 - u0)))
                } else {
                    (Point2::new(0.0, v1), (u0, u1))
                };
                let column = |j: usize| {
                    let made = across.get(j % lines).ok_or(bad())?;
                    made.get(i).copied().ok_or(bad())
                };
                // The four sides round the cell: the edge, its sense and its pcurve as the
                // skin has it, or, for a side that is a point, its vertex and the face's own
                // collapsed edge over its length.
                let sides = [
                    (row(i)?, Sense::Forward, Point2::new(0.0, v0), x, (u0, u1)),
                    (
                        column(j + 1)?,
                        Sense::Forward,
                        Point2::new(u1, 0.0),
                        y,
                        (v0, v1),
                    ),
                    (row(i + 1)?, Sense::Reversed, top, x, from),
                    (
                        column(j)?,
                        Sense::Reversed,
                        Point2::new(u0, 0.0),
                        y,
                        (v0, v1),
                    ),
                ];
                if let Some(plane) = wall.plane {
                    let ring: Vec<(EdgeId, Sense)> = sides
                        .iter()
                        .filter_map(|&(e, sense, ..)| e.map(|e| (e, sense)))
                        .collect();
                    faces.push(asm.face(Surface::Plane(plane), &[ring])?);
                    continue;
                }
                let points = [
                    (Point2::new(u0, v0), x, row_point(i)),
                    (Point2::new(u1, v0), y, column_point(j + 1)),
                    (Point2::new(u1, v1), -x, row_point(i + 1)),
                    (Point2::new(u0, v1), -y, column_point(j)),
                ];
                let mut uses = Vec::with_capacity(4);
                for ((e, sense, o, d, (a, b)), (start, way, vertex)) in
                    sides.into_iter().zip(points)
                {
                    uses.push(match (e, vertex) {
                        (Some(e), _) => EdgeUse::new(e, sense, line(o, d, span(a, b)?)?),
                        (None, Some(v)) => EdgeUse::new(
                            asm.collapsed(v)?,
                            Sense::Forward,
                            line(start, way, span(0.0, b - a)?)?,
                        ),
                        (None, None) => return Err(bad()),
                    });
                }
                faces.push(asm.face_records(
                    face_surface(Arc::new(wall.skin.clone())),
                    vec![LoopRecord::new(uses)],
                )?);
            }
        }
        let mut row = |i: usize| -> Vec<EdgeId> {
            along
                .get_mut(i)
                .map(core::mem::take)
                .into_iter()
                .flatten()
                .flatten()
                .collect()
        };
        Ok(Cells {
            faces,
            rows: [row(0), row(bands)],
            gone,
        })
    }

    /// Whether column line `j` (an index into `us`) is collapsed on a point.
    fn column_is_point(&self, j: usize) -> bool {
        let n = self.us.len().saturating_sub(1);
        let inner = |j: usize| self.points.inner.iter().any(|&(k, _)| k == j);
        (j == 0 && self.points.columns[0].is_some())
            || (j == n && self.points.columns[1].is_some())
            || inner(j)
            || (j == n && self.round && inner(0))
    }

    /// The cells, column after column, each from the first band to the last.
    fn walls(&self) -> Result<Vec<Wall>, MakeError> {
        let mut out = Vec::new();
        for (j, u) in self.us.windows(2).enumerate() {
            for (i, v) in self.vs.windows(2).enumerate() {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    return Err(bad());
                };
                let cell = Extent2d::from_bounds(u0, v0, u1, v1)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let skin = self
                    .skin
                    .restrict(&cell)
                    .map_err(|e| MakeError::from(LoftError::from(e)))?;
                let mut wall = Wall {
                    skin,
                    plane: None,
                    straight: [false; 4],
                    collapsed: false,
                };
                let (zone, solid) = match self.flat {
                    Flat::Skin => (None, false),
                    Flat::Sheet(zone) => (Some(zone), false),
                    Flat::Solid(zone) => (Some(zone), true),
                };
                if let Some(zone) = zone {
                    let refused = |r| MakeError::from(LoftError::Refused(r));
                    let sides = wall.sides();
                    if solid && wall.is_collapsed(zone) {
                        wall.collapsed = true;
                        wall.straight = sides.each_ref().map(|s| straight(s, zone));
                        out.push(wall);
                        continue;
                    }
                    let declared = [
                        i == 0 && self.points.rows[0].is_some(),
                        self.column_is_point(j + 1),
                        i + 2 == self.vs.len() && self.points.rows[1].is_some(),
                        self.column_is_point(j),
                    ];
                    let met = |(side, &declared): (&Vec<Point3>, &bool)| {
                        !declared && one_point(side, zone)
                    };
                    let meets = sides.iter().zip(&declared).any(met);
                    if meets && !solid {
                        return Err(refused(LoftRefusal::SectionsMeet { at: [u0, v0] }));
                    }
                    // A wall that closes on itself is no region of a plane.
                    let closed =
                        (self.round && self.us.len() == 2) || (self.across && self.vs.len() == 2);
                    if !closed && !meets {
                        // A solid's folded wall keeps the skin: `flatten` set no plane, but for
                        // one with no area at a point the sections share (PF3059).
                        let inner = |k: usize| self.points.inner.iter().any(|&(m, _)| m == k);
                        let touches = inner(j)
                            || inner(j + 1)
                            || (self.round && inner(0) && j + 2 == self.us.len());
                        let folded = wall.flatten(&sides, zone);
                        let no_area = matches!(folded, Err(Folded::NoArea));
                        if folded.is_err() && (!solid || (no_area && touches)) {
                            return Err(refused(LoftRefusal::Folded { at: [u0, v0] }));
                        }
                    }
                }
                out.push(wall);
            }
        }
        // A column collapsed in some bands only would leave a face with no area beside one.
        let bands = self.vs.len().saturating_sub(1).max(1);
        for (j, column) in out.chunks(bands).enumerate() {
            if column.iter().any(|w| w.collapsed) && !column.iter().all(|w| w.collapsed) {
                let at = [self.us.get(j).copied().unwrap_or(0.0), 0.0];
                return Err(LoftError::Refused(LoftRefusal::Folded { at }).into());
            }
        }
        Ok(out)
    }
}

/// The joints of a skin where every section passes through one point, as their index in `us`
/// with the point: each of `us` but a non-round skin's ends (`points`' columns there). The
/// skin is collapsed on a point there, and its faces meet at that vertex only, as the pin's
/// skin splits a sheet there (PF946); in a solid they are the corners the sections share
/// (PF3059).
pub(super) fn met_columns(
    skin: &NurbsSurface<3>,
    us: &[f64],
    round: bool,
    zone: f64,
) -> Result<Vec<(usize, Point3)>, LoftError> {
    let last = us.len().saturating_sub(1);
    let mut met = Vec::new();
    for (j, &u) in us.iter().enumerate() {
        if (!round && j == 0) || j == last {
            continue;
        }
        if let Some(p) = met_at(skin, u, zone)? {
            met.push((j, p));
        }
    }
    Ok(met)
}

/// The point the skin's line across the sections at `u` is collapsed on within `zone`, if it
/// is. Only where its ends meet within `zone` is the line read whole.
pub(super) fn met_at(
    skin: &NurbsSurface<3>,
    u: f64,
    zone: f64,
) -> Result<Option<Point3>, LoftError> {
    let dom = skin.domain();
    let side = [Approach::Above; 2];
    let [a, b] = [dom.y_min(), dom.y_max()].map(|v| skin.point([u, v], side));
    if Point3::from_array(a?).distance(Point3::from_array(b?)) > zone {
        return Ok(None);
    }
    let at: Vec<Point3> = skin
        .iso(ParamAxis::U, u)?
        .points()
        .iter()
        .map(|&p| Point3::from_array(p))
        .collect();
    Ok(one_point(&at, zone).then(|| mean(&at)))
}

/// `skin` with every line of its net across the sections that is one point within `zone`, but
/// not exactly one point, moved to one point; `None` when no line moves. A solid's walls meet
/// where the sections share a corner or a side (PF3059) only to within the zone, and a wall
/// collapsed there ([`Wall::is_collapsed`]), or meeting the others at a corner
/// ([`met_columns`]), must be so exactly, else the faces beside it keep a sliver of the gap
/// (near-singular, or crossing within it). The point is the nearest to the line's mean on both
/// `caps` (each a point of the cap's plane and its normal), the planes' common line, so that
/// the skin's first and last rows stay on their caps; where that point is farther than `zone`
/// from one of the line's points (planes at a small angle), the mean, which is within `zone`
/// of each. Each control point moves by at most `zone`, so the surface does too (positive
/// weights, the convex hull): a sub-zone net edit, decided from the net up front, not a retry.
pub(super) fn snapped_met(
    skin: &NurbsSurface<3>,
    caps: [(Point3, Vec3); 2],
    zone: f64,
) -> Result<Option<NurbsSurface<3>>, LoftError> {
    let mut net = skin.points().clone();
    let mut moved = false;
    for i in 0..net.nrows() {
        let Some(line) = net.row_mut(i) else {
            continue;
        };
        let at: Vec<Point3> = line.iter().map(|&p| Point3::from_array(p)).collect();
        if one_point(&at, zone) && at.first().is_some_and(|a| at.iter().any(|p| p != a)) {
            let m = mean(&at);
            let to = on_both(m, caps)
                .filter(|q| at.iter().all(|p| p.distance(*q) <= zone))
                .unwrap_or(m);
            line.fill(to.to_array());
            moved = true;
        }
    }
    if !moved {
        return Ok(None);
    }
    Ok(Some(skin.with_points(net)?))
}

/// The point nearest `m` on both planes (each a point and a normal), `m + a n0 + b n1` with
/// `a` and `b` from the 2 x 2 normal equations; `None` for parallel planes.
fn on_both(m: Point3, [(o0, n0), (o1, n1)]: [(Point3, Vec3); 2]) -> Option<Point3> {
    let (h0, h1) = ((o0 - m).dot(n0), (o1 - m).dot(n1));
    let (g00, g01, g11) = (n0.dot(n0), n0.dot(n1), n1.dot(n1));
    let det = g00 * g11 - g01 * g01;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (a, b) = ((h0 * g11 - h1 * g01) / det, (h1 * g00 - h0 * g01) / det);
    let q = m + n0 * a + n1 * b;
    q.is_finite().then_some(q)
}

/// Why a flat wall takes no plane: it has no area, or its sides cross.
enum Folded {
    NoArea,
    Crossed,
}

impl Wall {
    /// Whether every line of the net across the sections is one point within `zone`
    /// ([`Wall::collapsed`]).
    fn is_collapsed(&self, zone: f64) -> bool {
        let net = self.skin.points();
        (0..net.nrows()).all(|i| {
            net.row(i).is_some_and(|r| {
                let at: Vec<Point3> = r.iter().map(|&p| Point3::from_array(p)).collect();
                one_point(&at, zone)
            })
        })
    }

    /// The control points of the four sides round the wall: `v0`, `u1`, `v1`, `u0`, each the
    /// way the loop runs.
    fn sides(&self) -> [Vec<Point3>; 4] {
        let net = self.skin.points();
        let (u, v) = (net.nrows() - 1, net.ncols() - 1);
        let side = |count: usize, at: &dyn Fn(usize) -> (usize, usize)| {
            (0..=count)
                .filter_map(|k| {
                    let (i, j) = at(k);
                    net.get(i, j).copied().map(Point3::from_array)
                })
                .collect()
        };
        [
            side(u, &|k| (k, 0)),
            side(v, &|k| (u, k)),
            side(u, &|k| (u - k, v)),
            side(v, &|k| (0, v - k)),
        ]
    }

    /// Gives the wall its plane when it is flat within `zone`, facing the way the skin does.
    fn flatten(&mut self, sides: &[Vec<Point3>; 4], zone: f64) -> Result<(), Folded> {
        let corners: Vec<Point3> = sides.iter().filter_map(|s| s.first().copied()).collect();
        let ring: Vec<Point3> = sides
            .iter()
            .flat_map(|s| s.iter().take(s.len() - 1).copied())
            .collect();
        let net = self.skin.points().points();
        let all = || net.iter().map(|&p| Point3::from_array(p));
        let middle = mean(&ring);
        let mut twice = Vec3::new(0.0, 0.0, 0.0);
        for (&p, &q) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            twice += (p - middle).cross(q - middle);
        }
        let area = twice.length() > zone * zone;
        // With no area round the ring, the plane of the widest pair of points from the middle.
        let across = if area {
            twice
        } else {
            let far = all().map(|p| p - middle).max_by(longer).unwrap_or(twice);
            all()
                .map(|p| far.cross(p - middle))
                .max_by(longer)
                .unwrap_or(twice)
        };
        let Some(normal) = across.normalized().map(Vec3::from) else {
            return Err(Folded::NoArea);
        };
        if all().any(|p| (p - middle).dot(normal).abs() > zone) {
            return Ok(());
        }
        self.straight = [0, 1, 2, 3].map(|k| sides.get(k).is_some_and(|s| straight(s, zone)));
        let Some(x) = sides
            .iter()
            .filter_map(|s| Some(*s.last()? - *s.first()?))
            .max_by(longer)
        else {
            return Err(Folded::NoArea);
        };
        if !area {
            return Err(Folded::NoArea);
        }
        let quad = self.straight.iter().all(|&s| s);
        if quad && crosses(&corners, normal) {
            return Err(Folded::Crossed);
        }
        let frame = Frame::new(middle, normal, x).ok_or(Folded::NoArea)?;
        self.plane = Some(Plane::new(frame));
        Ok(())
    }
}

fn longer(a: &Vec3, b: &Vec3) -> core::cmp::Ordering {
    a.length_squared().total_cmp(&b.length_squared())
}

pub(super) fn mean(points: &[Point3]) -> Point3 {
    let sum = points
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, &p| s + (p - Point3::ORIGIN));
    Point3::ORIGIN + sum / points.len().max(1) as f64
}

/// Whether the points are one within `zone` of the first.
pub(super) fn one_point(points: &[Point3], zone: f64) -> bool {
    points
        .first()
        .is_some_and(|&a| points.iter().all(|p| p.distance(a) <= zone))
}

/// Whether the control points run one way along the chord of their ends, within `zone` of it.
fn straight(points: &[Point3], zone: f64) -> bool {
    let (Some(&a), Some(&b)) = (points.first(), points.last()) else {
        return false;
    };
    let chord = b - a;
    let Some(way) = chord.normalized().map(Vec3::from) else {
        // A side that is a point is on every line through it.
        return one_point(points, zone);
    };
    let mut reached = 0.0;
    points.iter().all(|&p| {
        let t = (p - a).dot(way);
        let on = (p - a - way * t).length() <= zone && t >= reached - zone;
        reached = reached.max(t);
        on && t <= chord.length() + zone
    })
}

/// Whether two opposite sides of the quadrilateral `corners` cross, seen along `normal`.
fn crosses(corners: &[Point3], normal: Vec3) -> bool {
    let &[a, b, c, d] = corners else { return false };
    let left = |p: Point3, q: Point3, r: Point3| (q - p).cross(r - p).dot(normal);
    let cut =
        |p, q, r, s| left(p, q, r) * left(p, q, s) < 0.0 && left(r, s, p) * left(r, s, q) < 0.0;
    cut(a, b, c, d) || cut(b, c, d, a)
}

/// The line between two vertices.
fn straight_between(
    asm: &Assembly<'_>,
    [a, b]: [VertexId; 2],
) -> Result<(Curve, Extent1d), MakeError> {
    let (p, q) = (asm.point(a)?, asm.point(b)?);
    Ok((Curve::Line(Line::new(p, q - p)?), span(0.0, 1.0)?))
}

fn point(c: &NurbsCurve<3>, u: f64, side: Approach) -> Result<Point3, MakeError> {
    c.point(u, side)
        .map(Point3::from_array)
        .map_err(|e| MakeError::from(LoftError::from(e)))
}
