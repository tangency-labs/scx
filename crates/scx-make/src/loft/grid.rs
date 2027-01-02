// Written for solidcorex. Apache-2.0.
//! The faces of a loft's skin (research 75 §4, task MK10; sheets, `PF123`): the skin cut at
//! parameters along its sections and across them, one face per cell, with the edges between
//! the faces shared and every pcurve an iso-line. A solid's walls and a lofted sheet are both
//! written here.
//!
//! A solid loft's row edge on the skin's iso-line, where its wall is joined from several given
//! segments, is written over its own length where its span of `u` is shorter than half that
//! ([`scx_curve::length_shift`], the pin's heal edit 14.1b decided up front, PF3602): the curve
//! check's radius test reads a ten-thousandth of the control box over the parameter's length,
//! so a closed run of 234 mm on one unit of `u` failed it for a turn of 0.01 mm that is fine.
//! The same curve, its knots moved; its wall pcurve is the same iso-line on the moved
//! parameter. Only there: a sheet's and a sweep's rows stay on the skin's parameter, which an
//! extension's exact pcurves and the check's intersections read them by.
//!
//! A sheet's flat walls are planes: a cell whose control points all lie within the zone of one
//! plane, so the wall does too (its weights are positive, and it is in their hull). An edge's pcurve
//! on a plane is within half the zone, though, so a wall with an edge farther off its plane stays
//! its piece of the skin ([`Grid::keep_skin`], scx#3826). An edge
//! between flat walls only, or at the rim of one, whose control points run one way along their
//! chord is a line; any other edge is the skin's iso-line.
//!
//! A skin solid's flat walls are planes too ([`Flat::Solid`], the pin's `flat_walls_as_planes`,
//! WR-782): a loft through three or more sections whose corners line up, or with lines beside
//! arcs, has trapezoids that the skin writes as bilinear, quadratic or cubic patches. There a
//! wall that is not flat, closes on itself, has a side that is one point, or whose sides cross
//! stays its piece of the skin, as the pin leaves such a wall its B-spline: the solid's
//! walls are decided, never refused, here.
//!
//! A solid's wall between two sides on one line has no area and is no face (issue 1477, two
//! rectangles hinged on a side). Where the sides cover one stretch of the line in the same
//! direction, that stretch is one edge, which the caps share. The rest of each side is where the
//! wall beside it runs along the line from one section's corner to the other's: that wall's own edge,
//! which the cap shares with it ([`OnLine`]). Sides on one line that share no stretch of it, or
//! that more than two sections have, are refused as [`LoftRefusal::Folded`]. So is a wall that
//! leaves the line between them, as where a section between has a curve there: it comes back to
//! the line the caps meet in.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, EdgeId, EdgeUse, FaceId, FinishCause, LoopRecord, OrientationCause, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2, Line, Line2, ParamShift, length_shift, shifted_nurbs};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface, pcurve_of};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::wall_fold::{Asked, Fold, Side, sides_cross, twice_area};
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
    /// The columns (indices into `us`' spans) whose row edges are written over their own
    /// length where their span is too short for it (the module doc, PF3602): a solid loft's
    /// walls joined from several given segments. Empty for none.
    pub(super) own_length: &'a [bool],
}

/// Which of a [`Grid`]'s walls are written as planes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Flat {
    /// Every wall its piece of the skin.
    Skin,
    /// A sheet's: a wall flat within the zone (mm) is its plane, unless an edge of it would find no
    /// pcurve there ([`Grid::keep_skin`]), and an edge straight within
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
    /// column only. A wall whose sides all run along one line has no face either ([`OnLine`]).
    Solid(f64),
    /// A skin solid's walls with no caps ([`loft_uncapped`](super::loft_uncapped)): as
    /// [`Flat::Solid`], but a wall collapsed onto a curve the sections share leaves no edge
    /// there, with no cap to bound ([`Cells::omitted`], PF3059), and a flat wall whose sides
    /// cross or that has no area is [`LoftRefusal::Folded`], as a sheet's is.
    Uncapped(f64),
}

/// The point a row of a skin is collapsed on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Tip {
    /// A vertex of its own here.
    At(Point3),
    /// This vertex, made already by the grid on the other side of it: the two meet there alone.
    On(VertexId),
}

/// The sides of a skin that are collapsed on a point, and the point: its first and last row
/// (across), an open skin's first and last column, and the inner columns where every section
/// passes through one point (`inner`: each an index into the grid's `us` and the point; index 0
/// of a closed skin is its seam). The pin's skin splits the sheet at such a column, its faces
/// there meeting at the one vertex (PF946).
pub(super) struct Points {
    pub(super) rows: [Option<Tip>; 2],
    pub(super) columns: [Option<Point3>; 2],
    pub(super) inner: Vec<(usize, Point3)>,
}

/// A [`Grid`]'s faces, and the edges along its first and last row.
pub(super) struct Cells {
    /// Column after column, each from the first band to the last.
    pub(super) faces: Vec<FaceId>,
    /// The first row's edges and the last's (none at a tip, and none for the last when it is
    /// the first), column after column, each with the sense the row runs it in. A collapsed
    /// column's edge is in both.
    pub(super) rows: [Vec<(EdgeId, Sense)>; 2],
    /// The first row's vertex and the last's, where they are points.
    pub(super) tips: [Option<VertexId>; 2],
    /// The columns collapsed onto the curve or the line ([`OnLine`]) their sections share
    /// ([`Flat::Solid`], PF3059),
    /// each with the edge of its rows, which the caps share: they have no faces, and are left
    /// out of `faces`. None under [`Flat::Uncapped`], where nothing is left of them.
    pub(super) gone: Vec<(usize, EdgeId)>,
    /// The columns with no faces, whether or not an edge is left in their place: those of `gone`,
    /// and every collapsed one under [`Flat::Uncapped`]. The columns' sources skip them.
    pub(super) omitted: Vec<usize>,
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
    rings: &[&[(EdgeId, Sense)]],
) -> Result<FaceId, MakeError> {
    let frame =
        Frame::new(cap.origin, cap.out, cap.x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let rings: Vec<Vec<(EdgeId, Sense)>> = rings
        .iter()
        .map(|edges| {
            if last {
                edges.to_vec()
            } else {
                (edges.iter().rev())
                    .map(|&(e, sense)| (e, sense.reversed()))
                    .collect()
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
    /// The farthest control point from the plane [`Wall::flatten`] read the wall by, mm; 0 before.
    off: f64,
    /// The sides that run straight, in the order `v0`, `u1`, `v1`, `u0`.
    straight: [bool; 4],
    /// A solid's wall whose rows are one curve (PF3059): every line of its net across the
    /// sections is one point within the zone, so the wall is within the zone of its first row
    /// (its weights are positive, and it is in their hull). It has no face; its rows are one
    /// edge, which the caps on either side share.
    collapsed: bool,
    /// A solid's wall whose sides all run along one line. It has no face.
    lined: Option<OnLine>,
}

/// How the two rows of a wall lie on the one line all its sides run along.
enum Rows {
    /// Both the same way and over a stretch of it together.
    Together(OnLine),
    /// They cover no stretch together, or run against each other.
    Apart,
    /// The wall leaves the line between them.
    Bowed,
}

/// How the two rows of a wall lie on the one line all its sides run along, both the same way and
/// over a stretch of it together.
#[derive(Debug, Clone, Copy)]
struct OnLine {
    /// The first row starts before the last, or with it.
    before: bool,
    /// The first row ends after the last.
    past: bool,
}

/// The curve of the edge on a side of a wall, given as its column, its band and the side in
/// [`Wall::sides`]' order, as the walls stand; `None` for a side that is a point. It pays before it
/// makes the curve: one unit for a line, one a control point for any other, for reading it on a
/// plane too.
type SideCurve<'a> = dyn FnMut(
        &[Wall],
        (usize, usize, usize),
        &mut Pay<'_>,
    ) -> Result<Option<(Curve, Extent1d)>, MakeError>
    + 'a;

/// Charges units for work that is begun after it.
type Pay<'a> = dyn FnMut(usize) -> Result<(), MakeError> + 'a;

/// The skin's `row` over `on` as an edge's curve, and the shift it is written by where that is over
/// its `own` length: where `on` is too short for it (the heal's rule, decided here: test 14 reads the
/// radius against the parameter's length, PF3602); its pcurves follow. The shift reads and copies the
/// whole row, so the row is paid for first, whether or not there is one.
fn row_over(
    row: &Arc<NurbsCurve<3>>,
    on: Extent1d,
    own: bool,
    pay: &mut Pay<'_>,
) -> Result<((Curve, Extent1d), Option<ParamShift>), MakeError> {
    pay(row.points().len())?;
    let moved = (own.then(|| length_shift(row, on)).flatten())
        .and_then(|s| Some((s, shifted_nurbs(row, s)?, s.extent(on)?)));
    Ok(match moved {
        Some((s, c, over)) => ((Curve::Nurbs(Arc::new(c)), over), Some(s)),
        None => ((Curve::Nurbs(Arc::clone(row)), on), None),
    })
}

impl Grid<'_> {
    /// Writes the faces into `asm`.
    ///
    /// The order the entities are made in: the vertices of the sides that are points; each
    /// column's vertices by level; each column's edges along the rows by level and then across
    /// by band (an open skin's last column across after them); and the faces.
    pub(super) fn write(
        &self,
        asm: &mut Assembly<'_>,
        cx: &mut Cx<'_>,
    ) -> Result<Cells, MakeError> {
        let (n, bands) = (
            self.us.len().saturating_sub(1),
            self.vs.len().saturating_sub(1),
        );
        if n == 0 || bands == 0 {
            return Err(bad());
        }
        let mut budget = cx.budget();
        let mut asked = Asked {
            budget: &mut budget,
            stop: cx.stop,
            owed: Vec::new(),
        };
        let walls = self.walls(&mut asked);
        let owed = asked.owed;
        cx.scratch.note_charged(budget.used());
        let mut walls = walls?;
        for owed in owed {
            cx.scratch.owe(owed, None);
        }
        let failed = |e| MakeError::from(LoftError::from(e));
        let mut at = |p: Option<Point3>| p.map(|p| asm.vertex(p)).transpose();
        let [low, high] = self.points.rows;
        let [left, right] = self.points.columns;
        let mut tip = |t: Option<Tip>| match t {
            Some(Tip::On(v)) => Ok(Some(v)),
            Some(Tip::At(p)) => at(Some(p)),
            None => Ok(None),
        };
        let row_points = [tip(low)?, tip(high)?];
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
        let columns = (self.us.iter().enumerate().take(lines))
            .map(|(j, &u)| match column_point(j) {
                Some(_) => Ok(None),
                None => self.skin.iso(ParamAxis::U, u).map(|c| Some(Arc::new(c))),
            })
            .collect::<Result<Vec<_>, _>>()
            .map_err(failed)?;
        // The curve of the row edge at level `i` of column `j`, as the walls stand, and the shift
        // it is written by.
        let row_curve =
            |asm: &Assembly<'_>, walls: &[Wall], j: usize, i: usize, pay: &mut Pay<'_>| {
                let (Some(Some(row)), Some(&[u, next])) = (rows.get(i), self.us.get(j..j + 2))
                else {
                    return Err(bad());
                };
                let on = span(u, next)?;
                let below = match i.checked_sub(1) {
                    None if self.across => Some(((j + n - shift % n) % n, bands - 1)),
                    below => below.map(|i| (j, i)),
                };
                let below = below.map(|(j, i)| (j, i, 2));
                let above = (i < bands).then_some((j, i, 0));
                if Self::is_line(walls, bands, [below, above]) {
                    pay(1)?;
                    let ends = [corner(j, i)?, corner(j + 1, i)?];
                    return Ok((straight_between(asm, ends)?, None));
                }
                let own = self.own_length.get(j).copied().unwrap_or(false);
                row_over(row, on, own, pay)
            };
        // The curve of the edge across band `i` at column line `j`, as the walls stand.
        let column_curve =
            |asm: &Assembly<'_>, walls: &[Wall], j: usize, i: usize, pay: &mut Pay<'_>| {
                let (Some(Some(column)), Some(&[a, b])) = (columns.get(j), self.vs.get(i..i + 2))
                else {
                    return Err(bad());
                };
                let before = match j.checked_sub(1) {
                    None if self.round => Some(n - 1),
                    before => before,
                };
                let beside = [before.map(|j| (j, i, 1)), (j < n).then_some((j, i, 3))];
                if Self::is_line(walls, bands, beside) {
                    pay(1)?;
                    return straight_between(asm, [corner(j, i)?, corner(j, i + 1)?]);
                }
                pay(column.points().len())?;
                Ok((Curve::Nurbs(Arc::clone(column)), span(a, b)?))
            };
        if self.flat != Flat::Skin {
            // The curve of side `k` of the wall at `(j, i)`; none for a side that is a point.
            let asm = &*asm;
            let mut curve =
                |walls: &[Wall], (j, i, k): (usize, usize, usize), pay: &mut Pay<'_>| {
                    let row = |i: usize, pay: &mut Pay<'_>| {
                        let (j, i) = on(j, i);
                        let there = rows.get(i).is_some_and(Option::is_some);
                        (there.then(|| row_curve(asm, walls, j % n, i, pay))).transpose()
                    };
                    let column = |j: usize, pay: &mut Pay<'_>| {
                        let j = j % lines;
                        let there = columns.get(j).is_some_and(Option::is_some);
                        (there.then(|| column_curve(asm, walls, j, i, pay))).transpose()
                    };
                    match k {
                        0 => Ok(row(i, pay)?.map(|(c, _)| c)),
                        1 => column(j + 1, pay),
                        2 => Ok(row(i + 1, pay)?.map(|(c, _)| c)),
                        _ => column(j, pay),
                    }
                };
            let before = budget.used();
            let kept = self.keep_skin(
                &mut walls,
                asm.resolution(),
                &mut curve,
                &mut budget,
                cx.stop,
            );
            cx.scratch.note_charged(budget.used() - before);
            kept?;
        }
        let walls = walls;
        // Writing the edges and the faces is not charged.
        let free: &mut Pay<'_> = &mut |_| Ok(());
        let wall = |j: usize, i: usize| walls.get(j * bands + i).ok_or(bad());
        // The row edges written on a parameter of their own ([`length_shift`]).
        let mut shifts: Vec<(EdgeId, ParamShift)> = Vec::new();
        let mut along: Vec<Vec<Option<EdgeId>>> = vec![Vec::with_capacity(n); levels];
        let mut across: Vec<Vec<Option<EdgeId>>> = Vec::with_capacity(lines);
        let mut gone = Vec::new();
        let mut omitted = Vec::new();
        for j in 0..lines {
            if j < n {
                // Two rows on one line are one edge where both run (the caps' other edges there are
                // the walls' beside it).
                if let Some(lined) = walls.get(j * bands).and_then(|w| w.lined) {
                    omitted.push(j);
                    let shared = if matches!(self.flat, Flat::Uncapped(_)) {
                        None
                    } else {
                        let from = corner(j, usize::from(lined.before))?;
                        let to = corner(j + 1, usize::from(lined.past))?;
                        let (curve, over) = straight_between(asm, [from, to])?;
                        let e = asm.edge(curve, over, [from, to])?;
                        gone.push((j, e));
                        Some(e)
                    };
                    for made in &mut along {
                        made.push(shared);
                    }
                }
                // A collapsed column's rows are its first row's edge.
                let collapsed = walls.get(j * bands).is_some_and(|w| w.collapsed);
                let bare = collapsed && matches!(self.flat, Flat::Uncapped(_));
                if collapsed {
                    omitted.push(j);
                }
                let mut first: Option<EdgeId> = None;
                let lined = walls.get(j * bands).is_some_and(|w| w.lined.is_some());
                let written = if lined { 0 } else { levels };
                for (i, (row, made)) in rows.iter().zip(&mut along).enumerate().take(written) {
                    if row.is_none() || bare {
                        made.push(None);
                        continue;
                    }
                    if let (true, Some(e)) = (collapsed, first) {
                        made.push(Some(e));
                        continue;
                    }
                    let ends = [corner(j, i)?, corner(j + 1, i)?];
                    let (curve, shift) = row_curve(asm, &walls, j, i, free)?;
                    let e = asm.edge(curve.0, curve.1, ends)?;
                    if let Some(s) = shift {
                        shifts.push((e, s));
                    }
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
            let mut made = Vec::with_capacity(bands);
            for i in 0..bands {
                let ends = [corner(j, i)?, corner(j, i + 1)?];
                let curve = column_curve(asm, &walls, j, i, free)?;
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
                if wall.collapsed || wall.lined.is_some() {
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
                // collapsed edge over it.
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
                        (Some(e), _) => {
                            let on = span(a, b)?;
                            let geom = match shifts.iter().find(|&&(s, _)| s == e) {
                                Some(&(_, shift)) => UseGeom::Pcurve {
                                    curve: Curve2::Line(Line2::new(o, d)?)
                                        .reparametrized(shift)
                                        .ok_or(MakeError::Defect(Defect::Interval))?,
                                    interval: shift
                                        .extent(on)
                                        .ok_or(MakeError::Defect(Defect::Interval))?,
                                },
                                None => line(o, d, on)?,
                            };
                            EdgeUse::new(e, sense, geom)
                        }
                        // A collapsed edge is over [0, 1], however wide its side of the cell is.
                        (None, Some(v)) => EdgeUse::new(
                            asm.collapsed(v)?,
                            Sense::Forward,
                            line(start, way * (b - a), span(0.0, 1.0)?)?,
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
        let row = |i: usize| -> Vec<(EdgeId, Sense)> {
            let mut out = Vec::with_capacity(n);
            for (j, &e) in along.get(i).into_iter().flatten().enumerate() {
                let rail = |j: usize| across.get(j % lines).and_then(|made| *made.first()?);
                let mut push = |e: Option<EdgeId>, sense| out.extend(e.map(|e| (e, sense)));
                let Some(lined) = walls.get(j * bands).and_then(|w| w.lined) else {
                    push(e, Sense::Forward);
                    continue;
                };
                // the walls' edges beside run from the first row to the last
                let first = i == 0;
                if lined.before == first {
                    let along = if first {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    push(rail(j), along);
                }
                push(e, Sense::Forward);
                if lined.past == first {
                    let along = if first {
                        Sense::Reversed
                    } else {
                        Sense::Forward
                    };
                    push(rail(j + 1), along);
                }
            }
            out
        };
        let rows = [row(0), row(bands)];
        Ok(Cells {
            faces,
            rows,
            tips: row_points,
            gone,
            omitted,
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
    fn walls(&self, asked: &mut Asked<'_>) -> Result<Vec<Wall>, MakeError> {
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
                let mut wall = Wall::on(skin);
                // Whether a wall collapsed on a shared curve is left out, and whether a folded
                // one keeps the skin.
                let (zone, solid, keeps_folds) = match self.flat {
                    Flat::Skin => (None, false, false),
                    Flat::Sheet(zone) => (Some(zone), false, false),
                    Flat::Solid(zone) => (Some(zone), true, true),
                    Flat::Uncapped(zone) => (Some(zone), true, false),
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
                    if solid && let Some(rows) = wall.on_line(&sides, zone) {
                        // One band round the loop, for the edges beside it to be the caps'.
                        let one = self.vs.len() == 2 && self.round && !self.across;
                        let (true, Rows::Together(lined)) = (one, rows) else {
                            return Err(refused(LoftRefusal::Folded { at: [u0, v0] }));
                        };
                        wall.lined = Some(lined);
                        wall.straight = [true; 4];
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
                        let folded = wall.flatten(&sides, zone, asked)?;
                        let no_area = matches!(folded, Some(Folded::NoArea));
                        if folded.is_some() && (!keeps_folds || (no_area && touches)) {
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

    /// Takes the plane from every wall with an edge the writer of the curves on a plane does not take
    /// there. A wall is flat within the zone, and that writer takes a curve within half of it
    /// (`Resolution::approx`), so it is asked itself, by the edge `curve` gives for a side of a wall as
    /// the walls stand. An edge is the skin's curve where either wall beside it is on the skin
    /// ([`Grid::is_line`]), so a wall that loses its plane may bend its neighbours' edges, and they are
    /// read again; each wall loses its plane once. The order makes no difference: a line is refused by
    /// where its ends are, which are the curve's too.
    fn keep_skin(
        &self,
        walls: &mut [Wall],
        res: Resolution,
        curve: &mut SideCurve<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), MakeError> {
        let bands = self.vs.len().saturating_sub(1).max(1);
        // Nearer than this the hull of its net settles a wall, whatever its edges are.
        let settled = 0.25 * res.zone().mm();
        // The walls from the last to the first, those to be read again before them.
        let (mut first, mut again) = ((0..walls.len()).rev(), Vec::new());
        while let Some(at) = again.pop().or_else(|| first.next()) {
            stop.check().map_err(LoftError::Stopped)?;
            budget.charge(1).map_err(LoftError::Exhausted)?;
            let (j, i) = (at / bands, at % bands);
            let wall = walls.get(at).filter(|w| w.off > settled);
            let Some(plane) = wall.and_then(|w| w.plane) else {
                continue;
            };
            let surface = Surface::Plane(plane);
            let mut taken = true;
            for side in 0..4 {
                stop.check().map_err(LoftError::Stopped)?;
                let pay = &mut |units: usize| {
                    let paid = budget.charge(units as u64);
                    paid.map_err(|e| LoftError::Exhausted(e).into())
                };
                if let Some((c, over)) = curve(walls, (j, i, side), pay)? {
                    stop.check().map_err(LoftError::Stopped)?;
                    taken = pcurve_of(&c, &surface, over, res).is_ok();
                }
                if !taken {
                    break;
                }
            }
            if !taken && let Some(wall) = walls.get_mut(at) {
                wall.plane = None;
                let beside = self.beside(j, i);
                again.extend(beside.iter().flatten().map(|&(j, i, _)| j * bands + i));
            }
        }
        Ok(())
    }

    /// Whether the edge the walls `beside` share, each a column, a band and a side of it, is written as
    /// a line: it is straight, and none of them is on the skin.
    fn is_line(walls: &[Wall], bands: usize, beside: [Option<(usize, usize, usize)>; 2]) -> bool {
        beside.into_iter().flatten().all(|(j, i, side)| {
            walls.get(j * bands + i).is_some_and(|w| {
                (w.plane.is_some() || w.collapsed || w.lined.is_some())
                    && w.straight.get(side).copied().unwrap_or(false)
            })
        })
    }

    /// What is across each side of the wall at column `j` and band `i`, in [`Wall::sides`]' order: its
    /// column, its band and its side there. `None` at an open end.
    fn beside(&self, j: usize, i: usize) -> [Option<(usize, usize, usize)>; 4] {
        let n = self.us.len().saturating_sub(1).max(1);
        let bands = self.vs.len().saturating_sub(1).max(1);
        // The last row of a skin closed across is the first, `shift` columns on.
        let shift = if self.across { self.shift % n } else { 0 };
        let below = match i.checked_sub(1) {
            None => (self.across).then(|| ((j + n - shift) % n, bands - 1, 2)),
            Some(i) => Some((j, i, 2)),
        };
        let above = if i + 1 < bands {
            Some((j, i + 1, 0))
        } else {
            self.across.then(|| ((j + shift) % n, 0, 0))
        };
        let after = if j + 1 < n {
            Some((j + 1, i, 3))
        } else {
            self.round.then_some((0, i, 3))
        };
        let before = match j.checked_sub(1) {
            None => self.round.then_some((n - 1, i, 1)),
            Some(j) => Some((j, i, 1)),
        };
        [below, after, above, before]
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

/// How far a rational side's part of a wall's area is first taken ([`Curve::area_part_to`]):
/// enough for the sign of a wall not much thinner than it is long.
const ROUGH: f64 = 1.0e-3;

/// Why a flat wall takes no plane: it is proved to have no area, or its sides to cross.
enum Folded {
    NoArea,
    Crossed,
}

/// Whether the wall of `skin` between `lo` and `hi` along the sections is one a solid's grid leaves
/// out with nothing on it for a column to end at: its sides run along one line, or, where there are
/// no caps to share its edge (`uncapped`), its rows are one curve.
pub(super) fn left_out(
    skin: &NurbsSurface<3>,
    (lo, hi): (f64, f64),
    uncapped: bool,
    zone: f64,
) -> Result<bool, LoftError> {
    let dom = skin.domain();
    let Some(cell) = Extent2d::from_bounds(lo, dom.y_min(), hi, dom.y_max()) else {
        return Ok(false);
    };
    let wall = Wall::on(skin.restrict(&cell)?);
    if wall.is_collapsed(zone) {
        return Ok(uncapped);
    }
    Ok(wall.on_line(&wall.sides(), zone).is_some())
}

impl Wall {
    /// The wall on `skin`, with nothing read of it yet.
    const fn on(skin: NurbsSurface<3>) -> Self {
        Self {
            skin,
            plane: None,
            off: 0.0,
            straight: [false; 4],
            collapsed: false,
            lined: None,
        }
    }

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

    /// How the rows of the wall lie on the line of the first, where each of its `sides`
    /// ([`Wall::sides`]) runs along it within `zone`; `None` where one does not. They are together
    /// where they share more than `zone` of it.
    fn on_line(&self, sides: &[Vec<Point3>; 4], zone: f64) -> Option<Rows> {
        let [first, _, last, _] = sides;
        // the last row's side runs round the wall, against the row
        let ([a0, .., a1], [b1, .., b0]) = (first.as_slice(), last.as_slice()) else {
            return None;
        };
        let way: Vec3 = (*a1 - *a0).normalized()?.into();
        let at = |p: Point3| (p - *a0).dot(way);
        // Only a wall shown to be thinner than the resolution is left out; one as wide has a face.
        let near = |p: &Point3| off_line(*p, *a0, *a1) < zone;
        if !sides
            .iter()
            .all(|s| straight(s, zone) && s.iter().all(near))
        {
            return None;
        }
        // The sides' points are not all: a section between the first and the last may leave the line.
        // The wall is in the hull of its net, its weights being above 0, so no point of it is farther
        // off than the farthest of these. (One within `zone` whose net is not is refused too.)
        let net = self.skin.points().rows().flatten();
        if !net.copied().map(Point3::from_array).all(|p| near(&p)) {
            return Some(Rows::Bowed);
        }
        let [a1, b0, b1] = [at(*a1), at(*b0), at(*b1)];
        Some(if a1.min(b1) - b0.max(0.0) > zone {
            Rows::Together(OnLine {
                before: b0 >= 0.0,
                past: a1 > b1,
            })
        } else {
            Rows::Apart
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

    /// The curves of the four sides, in [`Wall::sides`]' order.
    fn side_curves(&self) -> Result<Vec<Side>, LoftError> {
        let dom = self.skin.domain();
        [
            (ParamAxis::V, dom.y_min(), false),
            (ParamAxis::U, dom.x_max(), false),
            (ParamAxis::V, dom.y_max(), true),
            (ParamAxis::U, dom.x_min(), true),
        ]
        .into_iter()
        .map(|(axis, at, against)| {
            let curve = self.skin.iso(axis, at)?;
            Ok(Side {
                over: curve.domain(),
                curve: Curve::Nurbs(Arc::new(curve)),
                against,
            })
        })
        .collect()
    }

    /// Gives the wall its plane when it is flat within `zone`, facing the way its sides run
    /// round it (the way the skin does, over the wall as a whole). `Some` for a flat wall that
    /// is proved to take none. What is not proved is no refusal: a wall whose area's sign is not
    /// settled stays the skin's piece, which runs the right way whatever the sign, and one whose
    /// sides come together with no fold proved takes its plane; both owe
    /// [`Owed::FlatWallFold`].
    fn flatten(
        &mut self,
        sides: &[Vec<Point3>; 4],
        zone: f64,
        asked: &mut Asked<'_>,
    ) -> Result<Option<Folded>, LoftError> {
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
        // The plane's direction: the control ring's area, or the widest pair of points from the
        // middle where that is larger, as where a curved side's control polygon cancels the
        // rest of the ring. No wall whose four corners are in convex position is one of those.
        let far = all().map(|p| p - middle).max_by(longer).unwrap_or(twice);
        let across = all()
            .map(|p| far.cross(p - middle))
            .chain([twice])
            .max_by(longer)
            .unwrap_or(twice);
        let Some(mut normal) = across.normalized().map(Vec3::from) else {
            return Ok(Some(Folded::NoArea));
        };
        self.off = all().fold(0.0, |off, p| (p - middle).dot(normal).abs().max(off));
        if self.off > zone {
            return Ok(None);
        }
        self.straight = [0, 1, 2, 3].map(|k| sides.get(k).is_some_and(|s| straight(s, zone)));
        let Some(x) = sides
            .iter()
            .filter_map(|s| Some(*s.last()? - *s.first()?))
            .max_by(longer)
        else {
            return Ok(Some(Folded::NoArea));
        };
        // Which way the sides run round the plane, from the sides themselves: where one is curved
        // the control ring gives neither the area nor its sign.
        let quad = self.straight.iter().all(|&s| s);
        let curves = if quad {
            Vec::new()
        } else {
            self.side_curves()?
        };
        let least = zone * zone;
        let read = |rest| twice_area(sides, self.straight, &curves, middle, normal, rest);
        // Roughly first: the parts of a rational side cost by how far they are taken, and the
        // sign is mostly plain.
        // perf: a side of weights far apart costs 1e7 instructions (1 to 1e3) and up
        let area = match read(ROUGH) {
            Some(a) if a.lo <= least && a.hi >= -least && !quad => read(f64::EPSILON),
            rough => rough,
        };
        match area {
            Some(a) if a.lo > least => {}
            Some(a) if a.hi < -least => normal = -normal,
            // thinner than the zone over the wall's own size
            Some(a) if a.mag() <= zone * far.length() => return Ok(Some(Folded::NoArea)),
            _ => {
                asked.owe(Owed::FlatWallFold);
                return Ok(None);
            }
        }
        let Some(frame) = Frame::new(middle, normal, x) else {
            return Ok(Some(Folded::NoArea));
        };
        let crossed = if quad {
            crosses(&corners, normal)
        } else {
            match sides_cross(sides, &curves, self.straight, &frame, zone, asked)? {
                Fold::Clear => false,
                Fold::Folded => true,
                Fold::Unread => {
                    asked.owe(Owed::FlatWallFold);
                    false
                }
            }
        };
        if crossed {
            return Ok(Some(Folded::Crossed));
        }
        self.plane = Some(Plane::new(frame));
        Ok(None)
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

/// At most how far `b` is from `a`, rounding included.
fn at_most_apart(a: Point3, b: Point3) -> f64 {
    let d = [[b.x, a.x], [b.y, a.y], [b.z, a.z]].map(|[b, a]| Ivl::from(b).sub_ulp(Ivl::from(a)));
    norm3_upper(d.map(Ivl::mag))
}

/// At most how far `p` is from the line through `a` and `b`, rounding included: the length of
/// `(p - a) x (b - a)` over that of `b - a`, enclosed. Infinite where the two are one point.
fn off_line(p: Point3, a: Point3, b: Point3) -> f64 {
    let less = |p: Point3| {
        [[p.x, a.x], [p.y, a.y], [p.z, a.z]].map(|[p, a]| Ivl::from(p).sub_ulp(Ivl::from(a)))
    };
    let ([x, y, z], [i, j, k]) = (less(p), less(b));
    let minor = |a: Ivl, b: Ivl, c: Ivl, d: Ivl| a.mul_ulp(b).sub_ulp(c.mul_ulp(d));
    let across = [minor(y, k, z, j), minor(z, i, x, k), minor(x, j, y, i)];
    let [i, j, k] = [i, j, k].map(Ivl::square);
    let long = i.add_ulp(j).add_ulp(k).sqrt_ulp();
    let off = Ivl::from(norm3_upper(across.map(Ivl::mag))).div_ulp(long);
    // `div_ulp` gives the whole line where the length may be 0.
    off.hi
}

/// Whether the points are shown to lie nearer the first than `zone`. What measures exactly the
/// resolution is no point: only this lets a curve be left out.
pub(super) fn thin_point(points: &[Point3], zone: f64) -> bool {
    points
        .first()
        .is_some_and(|&a| points.iter().all(|&p| at_most_apart(a, p) < zone))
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::{Asked, Flat, Grid, Pay, Points, Wall, off_line, row_over, thin_point};
    use crate::MakeError;
    use crate::loft::LoftError;
    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::units::Resolution;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;

    const ZONE: f64 = 1e-5;

    /// Two lines along x = y, 1.0001e-5 apart, the first from 1.4e8 away to the origin: read from its
    /// far end the distance rounds to 9.9995e-6.
    #[test]
    fn a_distance_from_a_line_is_never_said_too_small() {
        let far = Point3::new(-1e8, -1e8, 0.0);
        let d = 1.0001e-5 * core::f64::consts::SQRT_2;
        for p in [Point3::new(-10.0, d - 10.0, 0.0), Point3::new(0.0, d, 0.0)] {
            for [a, b] in [[far, Point3::ORIGIN], [Point3::ORIGIN, far]] {
                let off = off_line(p, a, b);
                assert!(off >= ZONE, "{p:?} from {a:?}: {off}");
            }
        }
        // Near enough for the digits, it is as good as the distance.
        for (d, thin) in [(0.99999e-5, true), (1e-5, false), (1.00001e-5, false)] {
            let off = off_line(
                Point3::new(7.0, 0.0, d),
                Point3::ORIGIN,
                Point3::new(100.0, 0.0, 0.0),
            );
            assert_eq!(off < ZONE, thin, "{d}: {off}");
            assert!((off - d).abs() < 1e-15, "{d}: {off}");
        }
        let p = Point3::new(1.0, 2.0, 3.0);
        assert!(off_line(p, p, p) >= ZONE);
    }

    #[test]
    fn what_measures_the_resolution_is_no_point() {
        let at = |h: f64| [Point3::new(10.0, 0.0, 5.0), Point3::new(10.0, h, 5.0)];
        assert!(thin_point(&at(0.99999e-5), ZONE));
        assert!(!thin_point(&at(1e-5), ZONE));
        assert!(!thin_point(&at(1.00001e-5), ZONE));
        assert!(!thin_point(&at(f64::NAN), ZONE));
    }

    /// Four squares of 10 in a row, flat but for a corner of the first lifted by 1.6e-5 and one of the
    /// last by 3e-5: a wall with one corner lifted by `h` has its corners `h / 4` off its plane. The last
    /// loses its plane at the first edge read, which has the wall beside it looked at again, the first
    /// keeps it after four, and the two between have none read. A look at a wall is one unit, and so is
    /// an edge, each a line: five of each.
    #[test]
    fn every_edge_read_is_paid_for_and_can_be_stopped() {
        let lifted = [1.6e-5, 0.0, 0.0, 0.0, 3e-5];
        let row = lifted
            .iter()
            .zip(0..)
            .map(|(&z, i)| (10.0 * f64::from(i), z));
        let net = row
            .flat_map(|(x, z)| [[x, 0.0, z], [x, 10.0, 0.0]])
            .collect();
        let us = [0.0, 1.0, 2.0, 3.0, 4.0];
        let skin = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, net).unwrap(),
            None,
        )
        .unwrap();
        let grid = Grid {
            skin: &skin,
            us: &us,
            vs: &[0.0, 1.0],
            round: false,
            across: false,
            shift: 0,
            points: Points {
                rows: [None; 2],
                columns: [None; 2],
                inner: Vec::new(),
            },
            flat: Flat::Sheet(ZONE),
            own_length: &[],
        };
        // The planes left and the edges read, with `limit` units and the stop set at read `end`.
        let kept = |limit: u64, end: usize| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut asked = Asked {
                budget: &mut budget,
                stop: &stop,
                owed: Vec::new(),
            };
            let mut walls = grid.walls(&mut asked).unwrap();
            assert!(walls.iter().all(|w| w.plane.is_some()));
            if end == 0 {
                stop.set();
            }
            let mut reads = 0;
            let mut curve =
                |walls: &[Wall], (j, _, k): (usize, usize, usize), pay: &mut Pay<'_>| {
                    pay(1)?;
                    reads += 1;
                    if reads == end {
                        stop.set();
                    }
                    let sides = walls.get(j).unwrap().sides();
                    let side = sides.get(k).unwrap();
                    let (a, b) = (*side.first().unwrap(), *side.last().unwrap());
                    let over = Extent1d::new(0.0, 1.0).unwrap();
                    Ok(Some((Curve::Line(Line::new(a, b - a).unwrap()), over)))
                };
            let mut budget = Budget::new(limit);
            let got = grid.keep_skin(
                &mut walls,
                Resolution::DEFAULT,
                &mut curve,
                &mut budget,
                &stop,
            );
            let planes: Vec<bool> = walls.iter().map(|w| w.plane.is_some()).collect();
            (got.map(|()| planes), reads, budget.used())
        };
        let never = usize::MAX;
        assert_eq!(kept(10, never), (Ok(vec![true, true, true, false]), 5, 10));
        for limit in 0..10 {
            let (got, reads, _) = kept(limit, never);
            // the wall alone: no curve is begun
            assert!(limit > 1 || reads == 0, "{limit}: {reads}");
            let out = matches!(got, Err(MakeError::Loft(LoftError::Exhausted(_))));
            assert!(out, "{limit}: {got:?}");
        }
        // the last too: heard before the curve is taken onto the plane
        for end in 0..=5 {
            let (got, reads, _) = kept(u64::MAX, end);
            let stopped = matches!(got, Err(MakeError::Loft(LoftError::Stopped(_))));
            assert!(stopped && reads == end, "{end}: {got:?} after {reads}");
        }
    }

    /// A row of three points, 100 long, on one unit of `u` and on 100: only the first is moved to its
    /// own length. Each is paid for by its points, once, and a grant that does not hold them ends it.
    #[test]
    fn a_row_is_paid_for_before_it_is_moved() {
        for (end, moves) in [(1.0, true), (100.0, false)] {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5 * end, end, end]).unwrap();
            let points = vec![[0.0, 0.0, 0.0], [50.0, 0.0, 0.0], [100.0, 0.0, 0.0]];
            let row = Arc::new(NurbsCurve::new(knots, points, None).unwrap());
            let on = Extent1d::new(0.0, end).unwrap();
            let asked = |own: bool, limit: u64| {
                let (mut budget, mut bills) = (Budget::new(limit), Vec::new());
                let mut pay = |units: usize| {
                    bills.push(units);
                    let paid = budget.charge(units as u64);
                    paid.map_err(|e| LoftError::Exhausted(e).into())
                };
                let got = row_over(&row, on, own, &mut pay);
                (got.map(|(_, shift)| shift.is_some()), bills)
            };
            assert_eq!(asked(true, 3), (Ok(moves), vec![3]), "{end}");
            assert_eq!(asked(false, 3), (Ok(false), vec![3]), "{end}");
            let (short, bills) = asked(true, 2);
            let out = matches!(short, Err(MakeError::Loft(LoftError::Exhausted(_))));
            assert!(out && bills == [3], "{end}: {short:?}");
        }
    }
}
