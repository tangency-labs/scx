// Written for solidcorex. Apache-2.0.
//! Placing blocks: [`Transform2`], the `INSERT`'s placement, and [`Drawing::expand`].
//!
//! A placement is `p -> M p + t` with `M = R(rotation) S(scale)` (the scale first, then the
//! rotation), and an object coordinate system of extrusion down applied last as the mirror
//! `x -> -x`. The rotation is `sincosd` of the angle in degrees, so a quarter turn is the
//! exact matrix `[0 -1; 1 0]`; nested placements are composed as matrices, so a chain of
//! quarter turns and scales by powers of two is exact end to end.

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::NurbsCurve;
use scx_planar::{EllipseArc2, EllipseArcError, Segment};

use crate::error::{DxfCause, DxfError};
use crate::model::{
    Block, Drawing, Entity, Geometry, Insert, LayerId, Normal, OpenTurn, Path, Spline,
};
use crate::text::RawName;

const TAU: f64 = core::f64::consts::TAU;

/// A map of the plane `p -> M p + t`, with what is known of `M` beyond its entries.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transform2 {
    m: [f64; 4],
    t: [f64; 2],
    uniform: Option<f64>,
    mirrored: bool,
}

impl Transform2 {
    /// The identity.
    pub const IDENTITY: Self = Self {
        m: [1.0, 0.0, 0.0, 1.0],
        t: [0.0, 0.0],
        uniform: Some(1.0),
        mirrored: false,
    };

    /// `x -> -x`, the object coordinate system of extrusion `(0, 0, -1)`.
    pub const MIRROR_X: Self = Self {
        m: [-1.0, 0.0, 0.0, 1.0],
        t: [0.0, 0.0],
        uniform: Some(1.0),
        mirrored: true,
    };

    /// The matrix `[m0 m1; m2 m3]`, row by row.
    #[must_use]
    pub const fn matrix(&self) -> [f64; 4] {
        self.m
    }

    /// The translation.
    #[must_use]
    pub const fn translation(&self) -> [f64; 2] {
        self.t
    }

    /// The factor by which every length changes, when the map is a similarity (the same scale
    /// in every direction, tracked through composition, not found from the entries).
    #[must_use]
    pub const fn uniform_scale(&self) -> Option<f64> {
        self.uniform
    }

    /// Whether the map reverses orientation (its determinant is negative).
    #[must_use]
    pub const fn is_mirroring(&self) -> bool {
        self.mirrored
    }

    /// The image of the point `p`.
    #[must_use]
    pub fn apply(&self, p: Point2) -> Point2 {
        let [a, b, c, d] = self.m;
        Point2::new(a * p.x + b * p.y + self.t[0], c * p.x + d * p.y + self.t[1])
    }

    /// The image of the vector `v` (no translation).
    #[must_use]
    pub fn apply_vec(&self, v: Vec2) -> Vec2 {
        let [a, b, c, d] = self.m;
        Vec2::new(a * v.x + b * v.y, c * v.x + d * v.y)
    }

    /// This map, then `outer`.
    #[must_use]
    pub fn then(&self, outer: &Self) -> Self {
        let [a, b, c, d] = self.m;
        let [e, f, g, h] = outer.m;
        let t = outer.apply(Point2::new(self.t[0], self.t[1]));
        Self {
            m: [e * a + f * c, e * b + f * d, g * a + h * c, g * b + h * d],
            t: [t.x, t.y],
            uniform: self.uniform.zip(outer.uniform).map(|(a, b)| a * b),
            mirrored: self.mirrored != outer.mirrored,
        }
    }
}

/// A placement: the plane's map and the map of heights `z -> za z + zb`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Placement {
    xf: Transform2,
    za: f64,
    zb: f64,
}

impl Placement {
    const IDENTITY: Self = Self {
        xf: Transform2::IDENTITY,
        za: 1.0,
        zb: 0.0,
    };

    /// This placement, then `outer`.
    fn then(&self, outer: &Self) -> Self {
        Self {
            xf: self.xf.then(&outer.xf),
            za: outer.za * self.za,
            zb: outer.za * self.zb + outer.zb,
        }
    }
}

impl Insert {
    /// The map from the block's coordinates to its insert's, for the array cell at `column`
    /// and `row` (zero-based): scale, then rotation, then the base point moved to the
    /// insertion point plus the cell's offset (the spacings, along the rotated axes), and the
    /// mirror of an object coordinate system of extrusion down.
    ///
    /// `base` is the block's base point.
    #[must_use]
    pub fn transform(&self, base: Point2, normal: Normal, column: u32, row: u32) -> Transform2 {
        let (s, c) = fmath::sincosd(self.rotation_degrees);
        let [sx, sy, _] = self.scale;
        let m = [c * sx, -s * sy, s * sx, c * sy];
        let ox = f64::from(column) * self.column_spacing;
        let oy = f64::from(row) * self.row_spacing;
        let (cx, cy) = (c * ox - s * oy, s * ox + c * oy);
        let t = [
            self.at.x + cx - (m[0] * base.x + m[1] * base.y),
            self.at.y + cy - (m[2] * base.x + m[3] * base.y),
        ];
        let local = Transform2 {
            m,
            t,
            uniform: (sx.abs() == sy.abs()).then_some(sx.abs()),
            mirrored: (sx < 0.0) != (sy < 0.0),
        };
        match normal {
            Normal::Up => local,
            Normal::Down => local.then(&Transform2::MIRROR_X),
        }
    }
}

/// Why an entity could not be placed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RefusalCause {
    /// The insert names no block.
    UnknownBlock,
    /// The block is an external reference: its geometry is in another file.
    ExternalReference,
    /// The block (indirectly) inserts itself.
    Cycle,
    /// The image of a circle, arc or ellipse is not an ellipse arc.
    Ellipse(EllipseArcError),
    /// A coordinate of the image or the angle left out of a turn is not finite.
    NotFinite,
    /// The image of a spline is not a curve (the curve layer's name for why).
    Spline(&'static str),
}

/// An entity [`Drawing::expand`] could not place, or an insert it could not resolve.
#[derive(Clone, Debug, PartialEq)]
pub struct Refused {
    /// The line of the entity.
    pub line: u64,
    /// Why.
    pub cause: RefusalCause,
    /// The block that could not be inserted ([`RefusalCause::UnknownBlock`],
    /// [`RefusalCause::ExternalReference`], [`RefusalCause::Cycle`]), or the block the entity
    /// that could not be placed is in (`None`: model space).
    pub block: Option<RawName>,
}

/// The drawing with its inserts expanded.
#[derive(Clone, Debug, PartialEq)]
pub struct Expanded {
    /// Every entity in world coordinates, in file order, each insert replaced by its block's
    /// entities (arrays cell by cell, nested inserts in place). Entities that were not
    /// placed by an insert are as read; the others are normal [`Normal::Up`], on the insert's
    /// layer when they were on layer `0`.
    pub entities: Vec<Entity>,
    /// What could not be placed.
    pub refused: Vec<Refused>,
}

/// What a segment becomes.
enum Placed {
    Segment(Segment),
    Ellipse(EllipseArc2),
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

/// The ellipse arc `centre + u cos t + v sin t`, `t` from `start` through `sweep`, in the
/// form [`EllipseArc2`] holds (`major cos s + ratio perp(major) sin s`).
fn image_ellipse(
    centre: Point2,
    u: Vec2,
    v: Vec2,
    start: f64,
    sweep: f64,
) -> Result<EllipseArc2, EllipseArcError> {
    let uu = u.dot(u);
    let vv = v.dot(v);
    let uv = u.dot(v);
    // The parameter at which the point is farthest from the centre. Conjugate semi-diameters
    // that are perpendicular (a scale then a rotation) are already the axes: no angle needed
    // and the axes come out exact.
    let (major, minor, t0) = if uv == 0.0 {
        if uu >= vv {
            (u, v, 0.0)
        } else {
            (v, Vec2::new(-u.x, -u.y), core::f64::consts::FRAC_PI_2)
        }
    } else {
        let t0 = 0.5 * fmath::atan2(2.0 * uv, uu - vv);
        let (s, c) = fmath::sin_cos(t0);
        (
            Vec2::new(u.x * c + v.x * s, u.y * c + v.y * s),
            Vec2::new(v.x * c - u.x * s, v.y * c - u.y * s),
            t0,
        )
    };
    let ratio = (fmath::hypot(minor.x, minor.y) / fmath::hypot(major.x, major.y)).min(1.0);
    let cross = major.x * minor.y - major.y * minor.x;
    let a0 = start - t0;
    if cross >= 0.0 {
        EllipseArc2::from_sweep(centre, major, ratio, a0, sweep)
    } else {
        // The minor axis points the other way: the same curve in the negated parameter.
        EllipseArc2::from_sweep(centre, major, ratio, -(a0 + sweep), sweep)
    }
}

/// `open` is what an `ARC` over a half turn leaves out: under unequal scales its angles are read
/// there, not from its rounded ends.
fn place_segment(
    s: &Segment,
    open: Option<&OpenTurn>,
    xf: &Transform2,
) -> Result<Placed, RefusalCause> {
    let flip = |sense: Sense| {
        if xf.is_mirroring() {
            sense.reversed()
        } else {
            sense
        }
    };
    match (s, xf.uniform_scale()) {
        (Segment::Line { start, end }, _) => Ok(Placed::Segment(Segment::line(
            xf.apply(*start),
            xf.apply(*end),
        ))),
        (
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            },
            Some(_),
        ) => Ok(Placed::Segment(Segment::arc(
            xf.apply(*centre),
            xf.apply(*start),
            xf.apply(*end),
            flip(*sense),
        ))),
        (
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            },
            Some(k),
        ) => Ok(Placed::Segment(Segment::circle(
            xf.apply(*centre),
            radius * k,
            flip(*sense),
        ))),
        (
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            },
            None,
        ) => {
            // The arc's points are `centre + r (cos t, sin t)`: an ellipse through the linear
            // part of the map.
            let (r, from, sweep) = if let Some(turn) = open {
                let d = turn.towards_start;
                let at = fmath::atan2(d.y, d.x);
                // Open by less than a step of its angle, it is open still: a whole ellipse is what
                // `close_circle` makes, with its report.
                let sweep = (360.0 - turn.left_out).to_radians().min(TAU.next_down());
                let from = match sense {
                    Sense::Reversed => at - sweep,
                    Sense::Forward => at,
                };
                (turn.radius, from, sweep)
            } else {
                let a = *start - *centre;
                let b = *end - *centre;
                let (ts, te) = (fmath::atan2(a.y, a.x), fmath::atan2(b.y, b.x));
                let (from, to) = match sense {
                    Sense::Reversed => (te, ts),
                    Sense::Forward => (ts, te),
                };
                // Ends in one direction, to rounding, are a sweep of 0 or, from just behind, of a
                // whole turn. Both are refused, as a sweep of 0: nothing here tells an arc too short
                // for its angle from one too long, and neither is a whole ellipse.
                let sweep = (to - from).rem_euclid(TAU);
                let sweep = if sweep < TAU { sweep } else { 0.0 };
                (fmath::hypot(a.x, a.y), from, sweep)
            };
            let u = xf.apply_vec(Vec2::new(r, 0.0));
            let v = xf.apply_vec(Vec2::new(0.0, r));
            image_ellipse(xf.apply(*centre), u, v, from, sweep)
                .map(Placed::Ellipse)
                .map_err(RefusalCause::Ellipse)
        }
        (Segment::Circle { centre, radius, .. }, None) => {
            let u = xf.apply_vec(Vec2::new(*radius, 0.0));
            let v = xf.apply_vec(Vec2::new(0.0, *radius));
            image_ellipse(xf.apply(*centre), u, v, 0.0, TAU)
                .map(Placed::Ellipse)
                .map_err(RefusalCause::Ellipse)
        }
        _ => Err(RefusalCause::NotFinite),
    }
}

fn place_ellipse(e: &EllipseArc2, xf: &Transform2) -> Result<EllipseArc2, RefusalCause> {
    let centre = xf.apply(e.centre());
    let m = e.major();
    let perp = Vec2::new(-m.y, m.x);
    let start = e.start();
    let sweep = e.sweep();
    if xf.uniform_scale().is_some() {
        let major = xf.apply_vec(m);
        let r = if xf.is_mirroring() {
            // The image of the minor axis points the other way: negate the parameter.
            EllipseArc2::from_sweep(centre, major, e.ratio(), -(start + sweep), sweep)
        } else {
            EllipseArc2::from_sweep(centre, major, e.ratio(), start, sweep)
        };
        return r.map_err(RefusalCause::Ellipse);
    }
    let u = xf.apply_vec(m);
    let w = xf.apply_vec(perp);
    let v = Vec2::new(w.x * e.ratio(), w.y * e.ratio());
    image_ellipse(centre, u, v, start, sweep).map_err(RefusalCause::Ellipse)
}

fn place_spline(s: &Spline, xf: &Transform2) -> Result<Spline, RefusalCause> {
    let points: Vec<[f64; 2]> = s
        .curve
        .points()
        .iter()
        .map(|p| {
            let q = xf.apply(Point2::new(p[0], p[1]));
            [q.x, q.y]
        })
        .collect();
    let curve = NurbsCurve::new(
        s.curve.knot_vector().clone(),
        points,
        s.curve.weights().map(<[f64]>::to_vec),
    )
    .map_err(|e| RefusalCause::Spline(e.name()))?;
    Ok(Spline {
        curve,
        source: s.source.clone(),
        closed: s.closed,
        fit_points: s.fit_points.iter().map(|&p| xf.apply(p)).collect(),
    })
}

/// The geometry under the placement: one geometry, or for a path with an arc under a
/// non-uniform map, one per segment.
fn place_geometry(
    g: &Geometry,
    open: Option<&OpenTurn>,
    xf: &Transform2,
    out: &mut Vec<Geometry>,
) -> Result<(), RefusalCause> {
    match g {
        Geometry::Point(p) => out.push(Geometry::Point(xf.apply(*p))),
        Geometry::Segment(s) => out.push(match place_segment(s, open, xf)? {
            Placed::Segment(s) => Geometry::Segment(s),
            Placed::Ellipse(e) => Geometry::Ellipse(e),
        }),
        Geometry::Ellipse(e) => out.push(Geometry::Ellipse(place_ellipse(e, xf)?)),
        Geometry::Path(p) => {
            let placed = p
                .segments
                .iter()
                .map(|s| place_segment(s, None, xf))
                .collect::<Result<Vec<_>, _>>()?;
            if placed.iter().all(|p| matches!(p, Placed::Segment(_))) {
                out.push(Geometry::Path(Path {
                    segments: placed
                        .into_iter()
                        .filter_map(|p| match p {
                            Placed::Segment(s) => Some(s),
                            Placed::Ellipse(_) => None,
                        })
                        .collect(),
                    closed: p.closed,
                }));
            } else {
                out.extend(placed.into_iter().map(|p| match p {
                    Placed::Segment(s) => Geometry::Segment(s),
                    Placed::Ellipse(e) => Geometry::Ellipse(e),
                }));
            }
        }
        Geometry::Spline(s) => out.push(Geometry::Spline(place_spline(s, xf)?)),
        Geometry::Insert(_) => {}
    }
    Ok(())
}

fn geometry_finite(g: &Geometry) -> bool {
    match g {
        Geometry::Point(p) => finite(*p),
        Geometry::Segment(s) => segment_finite(s),
        Geometry::Ellipse(e) => {
            finite(e.centre()) && e.major().x.is_finite() && e.major().y.is_finite()
        }
        Geometry::Path(p) => p.segments.iter().all(segment_finite),
        Geometry::Spline(s) => s
            .curve
            .points()
            .iter()
            .all(|p| p.iter().all(|x| x.is_finite())),
        Geometry::Insert(_) => true,
    }
}

fn segment_finite(s: &Segment) -> bool {
    match s {
        Segment::Line { start, end } => finite(*start) && finite(*end),
        Segment::Arc {
            centre, start, end, ..
        } => finite(*centre) && finite(*start) && finite(*end),
        Segment::Circle { centre, radius, .. } => finite(*centre) && radius.is_finite(),
        _ => true,
    }
}

/// One step of the walk.
enum Frame<'d> {
    /// The entities of a block (or of model space) under a placement.
    Content {
        entities: &'d [Entity],
        next: usize,
        place: Placement,
        inherit: LayerId,
        /// Whether the insert that stands in the drawing is in paper space.
        paper: bool,
        node: Option<usize>,
        root: bool,
        within: Option<&'d RawName>,
    },
    /// The cells of an array insert, not yet started.
    Array {
        insert: &'d Insert,
        entity: &'d Entity,
        block: &'d Block,
        outer: Placement,
        inherit: LayerId,
        /// Whether the insert that stands in the drawing is in paper space.
        paper: bool,
        node: usize,
        cell: u64,
    },
}

impl Drawing {
    /// Places every `INSERT`: the drawing's entities with each insert replaced by its block's
    /// entities in world coordinates (nested inserts and arrays included).
    ///
    /// - A placement is exact as far as the arithmetic is: lengths scale by the scale's
    ///   absolute value, a circle or arc under a similarity stays a circle or arc of the
    ///   scaled radius (a mirror reverses its sense), a circle or arc under unequal scales
    ///   becomes an ellipse arc, and a spline's control points move with its knots and
    ///   weights kept.
    /// - An entity on layer `0` inside a block takes the insert's layer.
    /// - A block's entities are in the space, model or paper, of the insert that stands in the
    ///   drawing, through nested inserts; an entity's own flag inside a block says nothing.
    /// - An insert that names no block, an external reference, a cycle, or a placement with no
    ///   ellipse-arc image is returned in [`Expanded::refused`]; the rest is expanded. An entity
    ///   with a non-finite [`OpenTurn::left_out`] is refused as [`RefusalCause::NotFinite`].
    /// - The work is on the budget: one unit per entity visited, per array cell, per path
    ///   segment or spline point placed, and per step of a cycle check.
    ///
    /// # Errors
    ///
    /// [`DxfError`] (line 0) when the budget runs out or the stop is set.
    pub fn expand(&self, budget: &mut Budget, stop: &Stop) -> Result<Expanded, DxfError> {
        let exhausted = |_| DxfError::at(0, DxfCause::Exhausted);
        let mut out = Expanded {
            entities: Vec::new(),
            refused: Vec::new(),
        };
        // The nesting: each array's block and the array it was reached from.
        let mut nodes: Vec<(usize, Option<usize>)> = Vec::new();
        let mut stack = vec![Frame::Content {
            entities: &self.entities,
            next: 0,
            place: Placement::IDENTITY,
            inherit: LayerId(0),
            paper: false,
            node: None,
            root: true,
            within: None,
        }];
        let mut steps = 0u64;
        while let Some(frame) = stack.pop() {
            steps += 1;
            if steps.is_multiple_of(1024) && stop.is_set() {
                return Err(DxfError::at(0, DxfCause::Cancelled));
            }
            budget.charge(1).map_err(exhausted)?;
            match frame {
                Frame::Content {
                    entities,
                    next,
                    place,
                    inherit,
                    paper,
                    node,
                    root,
                    within,
                } => {
                    let Some(e) = entities.get(next) else {
                        continue;
                    };
                    stack.push(Frame::Content {
                        entities,
                        next: next + 1,
                        place,
                        inherit,
                        paper,
                        node,
                        root,
                        within,
                    });
                    let layer = if root || e.layer != LayerId(0) {
                        e.layer
                    } else {
                        inherit
                    };
                    let Geometry::Insert(ins) = &e.geometry else {
                        place_entity(e, layer, paper, &place, root, within, &mut out, budget)?;
                        continue;
                    };
                    let refuse = |cause, out: &mut Expanded| {
                        out.refused.push(Refused {
                            line: e.line,
                            cause,
                            block: Some(ins.block.clone()),
                        });
                    };
                    let Some(bi) = self.blocks.index_of(&ins.block.0) else {
                        refuse(RefusalCause::UnknownBlock, &mut out);
                        continue;
                    };
                    let Some(block) = self.blocks.get(bi) else {
                        continue;
                    };
                    if block.is_external() {
                        refuse(RefusalCause::ExternalReference, &mut out);
                        continue;
                    }
                    // Is `block` already being expanded above this entity?
                    let mut at = node;
                    let mut cyclic = false;
                    while let Some(n) = at {
                        budget.charge(1).map_err(exhausted)?;
                        let Some(&(b, parent)) = nodes.get(n) else {
                            break;
                        };
                        if b == bi {
                            cyclic = true;
                            break;
                        }
                        at = parent;
                    }
                    if cyclic {
                        refuse(RefusalCause::Cycle, &mut out);
                        continue;
                    }
                    nodes.push((bi, node));
                    stack.push(Frame::Array {
                        insert: ins,
                        entity: e,
                        block,
                        outer: place,
                        inherit: layer,
                        paper: if root { e.paper_space } else { paper },
                        node: nodes.len() - 1,
                        cell: 0,
                    });
                }
                Frame::Array {
                    insert,
                    entity,
                    block,
                    outer,
                    inherit,
                    paper,
                    node,
                    cell,
                } => {
                    let total = u64::from(insert.columns) * u64::from(insert.rows);
                    if cell >= total {
                        continue;
                    }
                    let cols = u64::from(insert.columns);
                    let (col, row) = (
                        u32::try_from(cell % cols).unwrap_or(0),
                        u32::try_from(cell / cols).unwrap_or(0),
                    );
                    stack.push(Frame::Array {
                        insert,
                        entity,
                        block,
                        outer,
                        inherit,
                        paper,
                        node,
                        cell: cell + 1,
                    });
                    let xf = insert.transform(block.base, entity.normal, col, row);
                    let local = Placement {
                        xf,
                        za: entity.normal.sign() * insert.scale[2],
                        zb: 0.0,
                    };
                    // The block's base height goes to the insert's height.
                    let local = Placement {
                        zb: entity.elevation - local.za * block.base_z,
                        ..local
                    };
                    stack.push(Frame::Content {
                        entities: &block.entities,
                        next: 0,
                        place: local.then(&outer),
                        inherit,
                        paper,
                        node: Some(node),
                        root: false,
                        within: Some(&block.name),
                    });
                }
            }
        }
        Ok(out)
    }
}

/// Places one entity that is not an insert, and appends it (or why not).
fn place_entity(
    e: &Entity,
    layer: LayerId,
    paper: bool,
    place: &Placement,
    root: bool,
    within: Option<&RawName>,
    out: &mut Expanded,
    budget: &mut Budget,
) -> Result<(), DxfError> {
    let refused = |cause| Refused {
        line: e.line,
        cause,
        block: within.cloned(),
    };
    if e.open_turn.is_some_and(|turn| !turn.left_out.is_finite()) {
        out.refused.push(refused(RefusalCause::NotFinite));
        return Ok(());
    }
    if root {
        out.entities.push(e.clone());
        return Ok(());
    }
    let size = match &e.geometry {
        Geometry::Path(p) => p.segments.len() as u64,
        Geometry::Spline(s) => s.curve.points().len() as u64,
        _ => 0,
    };
    budget
        .charge(size)
        .map_err(|_| DxfError::at(0, DxfCause::Exhausted))?;
    let mut placed = Vec::new();
    match place_geometry(&e.geometry, e.open_turn.as_ref(), &place.xf, &mut placed) {
        Err(cause) => out.refused.push(refused(cause)),
        Ok(()) if !placed.iter().all(geometry_finite) => {
            out.refused.push(refused(RefusalCause::NotFinite));
        }
        Ok(()) => {
            for geometry in placed {
                let open_turn = e.open_turn.map(|turn| {
                    let d = place.xf.apply_vec(turn.towards_start);
                    let k = place.xf.uniform_scale().unwrap_or_else(|| d.length());
                    OpenTurn {
                        radius: turn.radius * k,
                        left_out: turn.left_out,
                        towards_start: Vec2::new(d.x / k, d.y / k),
                    }
                });
                out.entities.push(Entity {
                    geometry,
                    layer,
                    elevation: place.za * e.elevation + place.zb + 0.0,
                    thickness: place.za * e.thickness + 0.0,
                    normal: Normal::Up,
                    paper_space: paper,
                    line: e.line,
                    open_turn,
                });
            }
        }
    }
    Ok(())
}
