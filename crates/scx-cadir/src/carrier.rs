// Written for solidcorex. Apache-2.0.
//! The model's carriers as Part 42 data in millimetres, each placed carrier resolved to where it
//! is, for the STEP build's own conversion (`scx_step::carriers`) to make into the kernel's kinds.
//!
//! The model's carriers are STEP's (86 CD0 study), so this step only changes units and resolves
//! placements: every length and point times the unit's size, angles, knots and weights as given,
//! and a frame as an `AXIS2_PLACEMENT_3D` with both directions stated. A placed carrier is its
//! basis moved by the placement, which must be rigid (a rotation within 64 ε, as the pin's
//! `is_rigid`): a mirror would turn a curve's sense and a scale its sizes, and neither is a
//! placement here. Each carrier is resolved once, the first time it is asked for, and a chain of
//! placements is followed without recursion, so a hostile chain costs its length and a cycle is a
//! typed [`Cause::Cycle`].

use std::sync::Arc;

use scx_p21::part42::geom;
use scx_p21::part42::geom::{Curve as G, Surface as GS};

use crate::cause::{Cause, PlacementFault};
use crate::index::Index;
use crate::key::Kind;
use crate::{CurveCarrier, Frame, Model, Placement, SurfaceCarrier};

/// 64 ε, the pin's `SIMILARITY` bound on a placement's squareness and scale.
const SIMILARITY: f64 = 64.0 * f64::EPSILON;

/// A curve carrier resolved: a curve, or a point (a degenerate curve).
#[derive(Clone, Debug)]
pub(crate) enum Made {
    /// A curve, in millimetres.
    Curve(Arc<geom::Curve>),
    /// A point, in millimetres.
    Point([f64; 3]),
}

/// A placement checked rigid, its translation in millimetres.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Rigid {
    r: [[f64; 3]; 3],
    t: [f64; 3],
}

impl Rigid {
    fn point(&self, p: [f64; 3]) -> [f64; 3] {
        let d = self.dir(p);
        [d[0] + self.t[0], d[1] + self.t[1], d[2] + self.t[2]]
    }

    fn dir(&self, v: [f64; 3]) -> [f64; 3] {
        let r = &self.r;
        [
            r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2],
            r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2],
            r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2],
        ]
    }

    /// The rows of `[R | t]`, `t` in millimetres.
    pub(crate) fn rows(&self) -> [[f64; 4]; 3] {
        let (r, t) = (&self.r, &self.t);
        [
            [r[0][0], r[0][1], r[0][2], t[0]],
            [r[1][0], r[1][1], r[1][2], t[1]],
            [r[2][0], r[2][1], r[2][2], t[2]],
        ]
    }

    fn placement(&self, p: &geom::Placement) -> geom::Placement {
        geom::Placement {
            origin: self.point(p.origin),
            axis: p.axis.map(|a| self.dir(a)),
            ref_direction: p.ref_direction.map(|x| self.dir(x)),
        }
    }

    fn points(&self, ps: &[[f64; 3]]) -> Vec<[f64; 3]> {
        ps.iter().map(|&p| self.point(p)).collect()
    }

    fn curve(&self, c: &geom::Curve) -> geom::Curve {
        use geom::Curve as C;
        match c {
            C::Line { origin, vector } => C::Line {
                origin: self.point(*origin),
                vector: geom::Vector {
                    orientation: self.dir(vector.orientation),
                    ..*vector
                },
            },
            C::Circle { position, radius } => C::Circle {
                position: self.placement(position),
                radius: *radius,
            },
            C::Ellipse {
                position,
                semi_axis_1,
                semi_axis_2,
            } => C::Ellipse {
                position: self.placement(position),
                semi_axis_1: *semi_axis_1,
                semi_axis_2: *semi_axis_2,
            },
            C::Hyperbola {
                position,
                semi_axis,
                semi_imag_axis,
            } => C::Hyperbola {
                position: self.placement(position),
                semi_axis: *semi_axis,
                semi_imag_axis: *semi_imag_axis,
            },
            C::Parabola {
                position,
                focal_dist,
            } => C::Parabola {
                position: self.placement(position),
                focal_dist: *focal_dist,
            },
            C::BSpline(b) => C::BSpline(Box::new(geom::BSplineCurve {
                points: self.points(&b.points),
                ..(**b).clone()
            })),
            C::Polyline(p) => C::Polyline(self.points(p)),
            // Only the kinds above are made from a model's carriers.
            other => other.clone(),
        }
    }

    fn surface(&self, s: &geom::Surface) -> geom::Surface {
        use geom::Surface as S;
        match s {
            S::Plane { position } => S::Plane {
                position: self.placement(position),
            },
            S::Cylinder { position, radius } => S::Cylinder {
                position: self.placement(position),
                radius: *radius,
            },
            S::Cone {
                position,
                radius,
                semi_angle,
            } => S::Cone {
                position: self.placement(position),
                radius: *radius,
                semi_angle: *semi_angle,
            },
            S::Sphere { position, radius } => S::Sphere {
                position: self.placement(position),
                radius: *radius,
            },
            S::Torus {
                position,
                major_radius,
                minor_radius,
            } => S::Torus {
                position: self.placement(position),
                major_radius: *major_radius,
                minor_radius: *minor_radius,
            },
            S::BSpline(b) => S::BSpline(Box::new(geom::BSplineSurface {
                points: b.points.iter().map(|row| self.points(row)).collect(),
                ..(**b).clone()
            })),
            S::Revolution { profile, axis } => S::Revolution {
                profile: Arc::new(self.curve(profile)),
                axis: geom::Axis1 {
                    origin: self.point(axis.origin),
                    direction: axis.direction.map(|d| self.dir(d)),
                },
            },
            S::Extrusion { profile, vector } => S::Extrusion {
                profile: Arc::new(self.curve(profile)),
                vector: geom::Vector {
                    orientation: self.dir(vector.orientation),
                    ..*vector
                },
            },
            other => other.clone(),
        }
    }
}

fn finite(xs: &[f64]) -> bool {
    xs.iter().all(|x| x.is_finite())
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `p` checked rigid, its translation scaled by `mm`.
pub(crate) fn rigid(p: &Placement, mm: f64) -> Result<Rigid, PlacementFault> {
    if !p.rows.iter().all(|r| finite(r)) {
        return Err(PlacementFault::NotFinite);
    }
    let r = [
        [p.rows[0][0], p.rows[0][1], p.rows[0][2]],
        [p.rows[1][0], p.rows[1][1], p.rows[1][2]],
        [p.rows[2][0], p.rows[2][1], p.rows[2][2]],
    ];
    let c = [
        [r[0][0], r[1][0], r[2][0]],
        [r[0][1], r[1][1], r[2][1]],
        [r[0][2], r[1][2], r[2][2]],
    ];
    let len = [
        dot(c[0], c[0]).sqrt(),
        dot(c[1], c[1]).sqrt(),
        dot(c[2], c[2]).sqrt(),
    ];
    if len
        .iter()
        .any(|&l| l.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater))
    {
        return Err(PlacementFault::NotSimilar);
    }
    let scale = (len[0] + len[1] + len[2]) / 3.0;
    let off = |a: [f64; 3], b: [f64; 3], la: f64, lb: f64| (dot(a, b) / (la * lb)).abs();
    let square = off(c[0], c[1], len[0], len[1]) <= SIMILARITY
        && off(c[0], c[2], len[0], len[2]) <= SIMILARITY
        && off(c[1], c[2], len[1], len[2]) <= SIMILARITY;
    if !square || len.iter().any(|&l| (l / scale - 1.0).abs() > SIMILARITY) {
        return Err(PlacementFault::NotSimilar);
    }
    let cross = [
        c[0][1] * c[1][2] - c[0][2] * c[1][1],
        c[0][2] * c[1][0] - c[0][0] * c[1][2],
        c[0][0] * c[1][1] - c[0][1] * c[1][0],
    ];
    if dot(cross, c[2]) < 0.0 {
        return Err(PlacementFault::Mirrored);
    }
    if (scale - 1.0).abs() > SIMILARITY {
        return Err(PlacementFault::Scales);
    }
    let t = [p.rows[0][3] * mm, p.rows[1][3] * mm, p.rows[2][3] * mm];
    if !finite(&t) {
        return Err(PlacementFault::NotFinite);
    }
    Ok(Rigid { r, t })
}

/// A memo slot: not asked yet, on the chain being resolved, or decided.
#[derive(Clone, Debug)]
enum Slot<T> {
    Open,
    Busy,
    Done(Result<T, Cause>),
}

/// The model's carriers, resolved on demand, once each.
pub(crate) struct Carriers<'m> {
    model: &'m Model,
    mm: f64,
    curves: Vec<Slot<Made>>,
    surfaces: Vec<Slot<Arc<geom::Surface>>>,
}

fn scaled(p: [f64; 3], mm: f64) -> [f64; 3] {
    [p[0] * mm, p[1] * mm, p[2] * mm]
}

fn placement(f: &Frame, mm: f64) -> geom::Placement {
    geom::Placement {
        origin: scaled(f.origin, mm),
        axis: Some(f.axis),
        ref_direction: Some(f.x),
    }
}

fn frame_finite(f: &Frame) -> bool {
    finite(&f.origin) && finite(&f.axis) && finite(&f.x)
}

/// A vector of the model as Part 42's: its own direction and its length in millimetres.
fn vector(v: [f64; 3], mm: f64) -> geom::Vector {
    geom::Vector {
        orientation: v,
        magnitude: dot(v, v).sqrt() * mm,
        scale: [1.0; 3],
    }
}

/// The slot at `i`; every index here comes from the model's own lists or its index.
fn slot<T>(slots: &[Slot<T>], i: usize) -> &Slot<T> {
    slots.get(i).unwrap_or(&Slot::Open)
}

fn set<T>(slots: &mut [Slot<T>], i: usize, to: Slot<T>) {
    if let Some(s) = slots.get_mut(i) {
        *s = to;
    }
}

impl<'m> Carriers<'m> {
    pub(crate) fn new(model: &'m Model, mm: f64) -> Self {
        Self {
            model,
            mm,
            curves: vec![Slot::Open; model.curves.len()],
            surfaces: vec![Slot::Open; model.surfaces.len()],
        }
    }

    /// The curve at `i`, resolved.
    pub(crate) fn curve(&mut self, ids: &Index<'_>, i: usize) -> Result<Made, Cause> {
        if let Slot::Done(r) = slot(&self.curves, i) {
            return r.clone();
        }
        // The chain of placements down to a carrier that is not placed (or one decided).
        let mut chain: Vec<(usize, Result<Rigid, Cause>)> = Vec::new();
        let mut at = i;
        let base = loop {
            let Some(c) = self.model.curves.get(at) else {
                break Err(Cause::Missing {
                    kind: Kind::Curve,
                    id: String::new(),
                });
            };
            match slot(&self.curves, at) {
                Slot::Done(r) => break r.clone(),
                Slot::Busy => {
                    break Err(Cause::Cycle {
                        kind: Kind::Curve,
                        id: c.id.clone(),
                    });
                }
                Slot::Open => {}
            }
            if let CurveCarrier::Placed { basis, placement } = &c.carrier {
                set(&mut self.curves, at, Slot::Busy);
                let place = rigid(placement, self.mm).map_err(|fault| Cause::Placement {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                    fault,
                });
                chain.push((at, place));
                match ids.get(Kind::Curve, basis) {
                    Ok(j) => at = j,
                    Err(e) => break Err(e),
                }
            } else {
                let r = self.base_curve(at);
                set(&mut self.curves, at, Slot::Done(r.clone()));
                break r;
            }
        };
        let mut made = base;
        for (k, place) in chain.into_iter().rev() {
            made = match (made, place) {
                (Err(e), _) | (Ok(_), Err(e)) => Err(e),
                (Ok(Made::Point(p)), Ok(r)) => Ok(Made::Point(r.point(p))),
                (Ok(Made::Curve(c)), Ok(r)) => Ok(Made::Curve(Arc::new(r.curve(&c)))),
            };
            set(&mut self.curves, k, Slot::Done(made.clone()));
        }
        made
    }

    /// A curve that is not placed.
    fn base_curve(&self, i: usize) -> Result<Made, Cause> {
        let mm = self.mm;
        let Some(c) = self.model.curves.get(i) else {
            return Err(Cause::Missing {
                kind: Kind::Curve,
                id: String::new(),
            });
        };
        let bad = || Cause::NotFinite {
            kind: Kind::Curve,
            id: c.id.clone(),
        };
        let ok = |b: bool| if b { Ok(()) } else { Err(bad()) };
        let made = match &c.carrier {
            CurveCarrier::Line { origin, direction } => {
                ok(finite(origin) && finite(direction))?;
                G::Line {
                    origin: scaled(*origin, mm),
                    vector: vector(*direction, 1.0),
                }
            }
            CurveCarrier::Circle { frame, radius } => {
                ok(frame_finite(frame) && radius.is_finite())?;
                G::Circle {
                    position: placement(frame, mm),
                    radius: radius * mm,
                }
            }
            CurveCarrier::Ellipse {
                frame,
                major,
                minor,
            } => {
                ok(frame_finite(frame) && major.is_finite() && minor.is_finite())?;
                G::Ellipse {
                    position: placement(frame, mm),
                    semi_axis_1: major * mm,
                    semi_axis_2: minor * mm,
                }
            }
            CurveCarrier::Parabola { frame, focal } => {
                ok(frame_finite(frame) && focal.is_finite())?;
                G::Parabola {
                    position: placement(frame, mm),
                    focal_dist: focal * mm,
                }
            }
            CurveCarrier::Hyperbola {
                frame,
                major,
                minor,
            } => {
                ok(frame_finite(frame) && major.is_finite() && minor.is_finite())?;
                G::Hyperbola {
                    position: placement(frame, mm),
                    semi_axis: major * mm,
                    semi_imag_axis: minor * mm,
                }
            }
            CurveCarrier::Nurbs(n) => {
                ok(finite(&n.knots)
                    && n.points.iter().all(|p| finite(p))
                    && n.weights.as_deref().is_none_or(finite))?;
                // The full knot vector, each knot once: the STEP conversion repeats each by its
                // multiplicity, so this is the same vector, not regrouped.
                G::BSpline(Box::new(geom::BSplineCurve {
                    degree: n.degree as usize,
                    points: n.points.iter().map(|&p| scaled(p, mm)).collect(),
                    weights: n.weights.clone(),
                    knots: n.knots.clone(),
                    multiplicities: vec![1; n.knots.len()],
                    form: geom::CurveForm::Unspecified,
                    closed: geom::Logical::Unknown,
                    self_intersect: geom::Logical::Unknown,
                    knot_spec: geom::KnotSpec::Unspecified,
                }))
            }
            CurveCarrier::NurbsWeighted(_) => {
                return Err(Cause::Unsupported {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                    name: "NURBS curve of weighted points".to_owned(),
                });
            }
            // As for a surface with a definition: its net would do, but not in silence.
            CurveCarrier::Form(_) => {
                return Err(Cause::Unsupported {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                    name: "NURBS form of a line, circle or ellipse".to_owned(),
                });
            }
            CurveCarrier::Polyline { points } => {
                ok(points.iter().all(|p| finite(p)))?;
                G::Polyline(points.iter().map(|&p| scaled(p, mm)).collect())
            }
            CurveCarrier::Degenerate { point } => {
                ok(finite(point))?;
                return Ok(Made::Point(scaled(*point, mm)));
            }
            CurveCarrier::Other { kind } => {
                return Err(Cause::Unsupported {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                    name: kind.clone(),
                });
            }
            // `curve` resolves a placed carrier before it reaches here; one that did would be
            // a chain this step cannot follow.
            CurveCarrier::Placed { .. } => {
                return Err(Cause::Cycle {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                });
            }
        };
        Ok(Made::Curve(Arc::new(made)))
    }

    /// The curve `id` a surface sweeps, resolved; a point is refused.
    fn profile(&mut self, ids: &Index<'_>, id: &str) -> Result<Arc<geom::Curve>, Cause> {
        let j = ids.get(Kind::Curve, id)?;
        match self.curve(ids, j)? {
            Made::Curve(c) => Ok(c),
            Made::Point(_) => Err(Cause::Point {
                kind: Kind::Curve,
                id: id.to_owned(),
            }),
        }
    }

    /// The surface at `i`, resolved.
    pub(crate) fn surface(
        &mut self,
        ids: &Index<'_>,
        i: usize,
    ) -> Result<Arc<geom::Surface>, Cause> {
        if let Slot::Done(r) = slot(&self.surfaces, i) {
            return r.clone();
        }
        let mut chain: Vec<(usize, Result<Rigid, Cause>)> = Vec::new();
        let mut at = i;
        let base = loop {
            let Some(s) = self.model.surfaces.get(at) else {
                break Err(Cause::Missing {
                    kind: Kind::Surface,
                    id: String::new(),
                });
            };
            match slot(&self.surfaces, at) {
                Slot::Done(r) => break r.clone(),
                Slot::Busy => {
                    break Err(Cause::Cycle {
                        kind: Kind::Surface,
                        id: s.id.clone(),
                    });
                }
                Slot::Open => {}
            }
            if let SurfaceCarrier::Placed { basis, placement } = &s.carrier {
                set(&mut self.surfaces, at, Slot::Busy);
                let place = rigid(placement, self.mm).map_err(|fault| Cause::Placement {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                    fault,
                });
                chain.push((at, place));
                match ids.get(Kind::Surface, basis) {
                    Ok(j) => at = j,
                    Err(e) => break Err(e),
                }
            } else {
                let r = self.base_surface(ids, at);
                set(&mut self.surfaces, at, Slot::Done(r.clone()));
                break r;
            }
        };
        let mut made = base;
        for (k, place) in chain.into_iter().rev() {
            made = match (made, place) {
                (Err(e), _) | (Ok(_), Err(e)) => Err(e),
                (Ok(s), Ok(r)) => Ok(Arc::new(r.surface(&s))),
            };
            set(&mut self.surfaces, k, Slot::Done(made.clone()));
        }
        made
    }

    /// A surface that is not placed.
    fn base_surface(&mut self, ids: &Index<'_>, i: usize) -> Result<Arc<geom::Surface>, Cause> {
        let mm = self.mm;
        let model = self.model;
        let Some(s) = model.surfaces.get(i) else {
            return Err(Cause::Missing {
                kind: Kind::Surface,
                id: String::new(),
            });
        };
        let bad = || Cause::NotFinite {
            kind: Kind::Surface,
            id: s.id.clone(),
        };
        let ok = |b: bool| if b { Ok(()) } else { Err(bad()) };
        let made = match &s.carrier {
            SurfaceCarrier::Plane { frame } => {
                ok(frame_finite(frame))?;
                GS::Plane {
                    position: placement(frame, mm),
                }
            }
            SurfaceCarrier::Cylinder { frame, radius } => {
                ok(frame_finite(frame) && radius.is_finite())?;
                GS::Cylinder {
                    position: placement(frame, mm),
                    radius: radius * mm,
                }
            }
            SurfaceCarrier::Cone {
                frame,
                radius,
                half_angle,
            } => {
                ok(frame_finite(frame) && radius.is_finite() && half_angle.is_finite())?;
                GS::Cone {
                    position: placement(frame, mm),
                    radius: radius * mm,
                    semi_angle: *half_angle,
                }
            }
            SurfaceCarrier::Sphere { frame, radius } => {
                ok(frame_finite(frame) && radius.is_finite())?;
                GS::Sphere {
                    position: placement(frame, mm),
                    radius: radius * mm,
                }
            }
            SurfaceCarrier::Torus {
                frame,
                major,
                minor,
            } => {
                ok(frame_finite(frame) && major.is_finite() && minor.is_finite())?;
                GS::Torus {
                    position: placement(frame, mm),
                    major_radius: major * mm,
                    minor_radius: minor * mm,
                }
            }
            SurfaceCarrier::Nurbs(n) => {
                ok(finite(&n.u_knots)
                    && finite(&n.v_knots)
                    && n.points.iter().flatten().all(|p| finite(p))
                    && n.weights
                        .as_ref()
                        .is_none_or(|w| w.iter().all(|r| finite(r))))?;
                GS::BSpline(Box::new(geom::BSplineSurface {
                    u_degree: n.u_degree as usize,
                    v_degree: n.v_degree as usize,
                    points: n
                        .points
                        .iter()
                        .map(|row| row.iter().map(|&p| scaled(p, mm)).collect())
                        .collect(),
                    weights: n.weights.clone(),
                    u_knots: n.u_knots.clone(),
                    u_multiplicities: vec![1; n.u_knots.len()],
                    v_knots: n.v_knots.clone(),
                    v_multiplicities: vec![1; n.v_knots.len()],
                    form: geom::SurfaceForm::Unspecified,
                    u_closed: geom::Logical::Unknown,
                    v_closed: geom::Logical::Unknown,
                    self_intersect: geom::Logical::Unknown,
                    knot_spec: geom::KnotSpec::Unspecified,
                }))
            }
            SurfaceCarrier::Extrusion { profile, vector: v } => {
                ok(finite(v))?;
                GS::Extrusion {
                    profile: self.profile(ids, profile)?,
                    vector: vector(*v, mm),
                }
            }
            SurfaceCarrier::Revolution {
                profile,
                origin,
                axis,
            } => {
                ok(finite(origin) && finite(axis))?;
                GS::Revolution {
                    profile: self.profile(ids, profile)?,
                    axis: geom::Axis1 {
                        origin: scaled(*origin, mm),
                        direction: Some(*axis),
                    },
                }
            }
            SurfaceCarrier::Other { kind } => {
                return Err(Cause::Unsupported {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                    name: kind.clone(),
                });
            }
            SurfaceCarrier::NurbsWeighted(_) => {
                return Err(Cause::Unsupported {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                    name: "NURBS surface of weighted points".to_owned(),
                });
            }
            // Its net would build the face, but nothing here can say yet that the definition
            // was left out (PF10819), so it is refused by its kind and not lost in silence.
            SurfaceCarrier::Defined(d) => {
                return Err(Cause::Unsupported {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                    name: d.definition.kind().to_owned(),
                });
            }
            // As for curves: `surface` resolves a placed carrier first.
            SurfaceCarrier::Placed { .. } => {
                return Err(Cause::Cycle {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                });
            }
        };
        Ok(Arc::new(made))
    }
}
