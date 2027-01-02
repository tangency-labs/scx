// Derived from solidcore `solidcore/crates/solidcore-step/src/write.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's `crates/step`,
// MIT OR Apache-2.0).
// Upstream record (verbatim from that file): Writing ISO 10303-21: a DATA section built
// entity by entity, and [`crate::geom`] curves and surfaces as ISO 10303-42 entities.
// Identical geometric entities are written once and shared, as the reader shares them;
// topological ones are distinct ([`Writer::add_distinct`]). [`topology`] writes a schema 4
// record's solids.
// Changes: only the Part 42 half of that file moves here (`GeomWriter` and its helpers; the
// Part 21 layer is `crate::write`, and `topology` and `product` go with the body mapping to
// `scx-step`). It writes `super::geom` (the reader's data) where the pin wrote its kernel's
// own geometry: an absent `axis`, `ref_direction` or `direction` is written `$`, and a
// `VECTOR` from its orientation and its magnitude times its unit factor. `CURVE_REPLICA` and
// `SURFACE_REPLICA` are written with their operator. `GeomWriter` and its methods become free functions over a
// `Writer` that return `Result`, refusing a value with no ISO 10303-42 form: `point`,
// `point_in`, `direction`, `direction_in`, `vector_in`, `placement`, `placement_in`,
// `axis1`, `curve`, `curve_in`, `trims`, `bspline_curve`, `surface`, `bspline_surface`,
// `pcurve_context` (now written each time and shared by `Writer::add`, was kept in a field)
// and `coords` differ; `GeomWriter::new` goes. `s`, `r`, `f`, `e`, `list`, `reals`, `ints`,
// `logical`, `boolean`, `curve_form`, `surface_form` and `knot_spec` are new here (the pin's
// take `Param` values of its own writer); `pcurve`, `pcurve_item`, `opt_ref`, `refuse` and
// `Space` are new.
//! ISO 10303-42 curves and surfaces of [`super::geom`] written into a [`Writer`], so that
//! [`super::read::Reader`] reads back the same values, bit for bit in millimetres.
//!
//! The values are in millimetres and radians. Lengths are written in the writer's unit
//! ([`Writer::length_unit`], the millimetre unless asked otherwise; in another one each is rounded
//! once more) and angles in radians: the representation context the caller writes must say so. In a
//! surface's parameter space a number is a length where that surface's parameter is one, so a
//! pcurve is written by what its surface is. Identical entities are shared through [`Writer::add`], as the
//! reader shares them; a shared [`std::sync::Arc`] is written out again each time it is met and
//! found to be the same instances.
//!
//! A value with no ISO 10303-42 form is refused as [`Unwritable::Geometry`]: a
//! point or direction off the plane of a 2D parameter space, a placement with an axis there, a
//! surface curve or a 3D offset curve there, and a vector whose components have different
//! unit factors (one read in a parameter space with an angle on one axis and a length on the
//! other). So is a conic there where the unit is not the millimetre: in another it is no conic of
//! its kind.

use super::geom::{
    Associated, Axis1, BSplineCurve, BSplineSurface, Curve, CurveForm, KnotSpec, Logical, P3,
    Pcurve, Placement, PreferredRep, Surface, SurfaceCurveKind, SurfaceForm, Trim, TrimPreference,
    Vector,
};
use crate::error::{NoPart42Form, P21Error, Refusal, Unwritable};
use crate::exchange::{Instance, Param, Record};
use crate::product::Operator;
use crate::write::Writer;

use super::read::{ParamKind, param_kinds};

/// A result whose error is a [`P21Error`].
type Result<T> = core::result::Result<T, P21Error>;

/// The space a value is written in.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Space {
    /// Model space: three coordinates.
    Model,
    /// A surface's 2D parameter space: two coordinates, z = 0. With each, how many millimetres (or
    /// radians, or ones) its number in the file counts.
    Parameter([f64; 2]),
}

impl Space {
    /// The parameter space of `sf` in the unit of `w`.
    fn of(w: &Writer, sf: &Surface) -> Self {
        let (u, v) = param_kinds(sf);
        Self::Parameter([u, v].map(|kind| factor(w, kind)))
    }

    /// What its coordinates are divided by, `mm` for a length in model space.
    fn divisors(self, mm: f64) -> P3 {
        match self {
            Self::Model => [mm; 3],
            Self::Parameter([u, v]) => [u, v, 1.0],
        }
    }

    /// The size `x` of a conic: a length in model space.
    fn radius(self, w: &Writer, x: f64) -> Result<Param> {
        match self {
            Self::Model => Ok(length(w, x)),
            Self::Parameter([u, v]) if u == v => Ok(f(x / u)),
            Self::Parameter(_) => refuse(NoPart42Form::MixedUnitConic),
        }
    }
}

/// How many millimetres, radians or ones a number of `kind` counts in the unit of `w`.
fn factor(w: &Writer, kind: ParamKind) -> f64 {
    match kind {
        ParamKind::Length => w.length_unit().mm(),
        ParamKind::Angle | ParamKind::Plain => 1.0,
    }
}

/// Refuse geometry that has no ISO 10303-42 form.
fn refuse<T>(cause: NoPart42Form) -> Result<T> {
    Err(P21Error::Refused(Refusal::Unwritable {
        id: None,
        cause: Unwritable::Geometry(cause),
    }))
}

fn s() -> Param {
    Param::Str(String::new())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

fn f(x: f64) -> Param {
    Param::Real(x)
}

/// The length `mm` in the unit of `w`.
fn length(w: &Writer, mm: f64) -> Param {
    f(w.length(mm))
}

fn e(name: &str) -> Param {
    Param::Enum(name.into())
}

fn list(v: Vec<Param>) -> Param {
    Param::List(v)
}

fn reals(v: &[f64]) -> Param {
    list(v.iter().map(|x| f(*x)).collect())
}

fn ints(v: &[usize]) -> Param {
    list(v.iter().map(|x| Param::Int(*x as i64)).collect())
}

/// A reference, or `$`.
fn opt_ref(id: Option<u64>) -> Param {
    id.map_or(Param::Unset, r)
}

fn logical(l: Logical) -> Param {
    e(match l {
        Logical::True => "T",
        Logical::False => "F",
        Logical::Unknown => "U",
    })
}

fn boolean(b: bool) -> Param {
    e(if b { "T" } else { "F" })
}

fn curve_form(f: CurveForm) -> Param {
    e(match f {
        CurveForm::PolylineForm => "POLYLINE_FORM",
        CurveForm::CircularArc => "CIRCULAR_ARC",
        CurveForm::EllipticArc => "ELLIPTIC_ARC",
        CurveForm::ParabolicArc => "PARABOLIC_ARC",
        CurveForm::HyperbolicArc => "HYPERBOLIC_ARC",
        CurveForm::Unspecified => "UNSPECIFIED",
    })
}

fn surface_form(f: SurfaceForm) -> Param {
    e(match f {
        SurfaceForm::PlaneSurf => "PLANE_SURF",
        SurfaceForm::CylindricalSurf => "CYLINDRICAL_SURF",
        SurfaceForm::ConicalSurf => "CONICAL_SURF",
        SurfaceForm::SphericalSurf => "SPHERICAL_SURF",
        SurfaceForm::ToroidalSurf => "TOROIDAL_SURF",
        SurfaceForm::SurfOfRevolution => "SURF_OF_REVOLUTION",
        SurfaceForm::RuledSurf => "RULED_SURF",
        SurfaceForm::GeneralisedCone => "GENERALISED_CONE",
        SurfaceForm::QuadricSurf => "QUADRIC_SURF",
        SurfaceForm::SurfOfLinearExtrusion => "SURF_OF_LINEAR_EXTRUSION",
        SurfaceForm::Unspecified => "UNSPECIFIED",
    })
}

fn knot_spec(k: KnotSpec) -> Param {
    e(match k {
        KnotSpec::UniformKnots => "UNIFORM_KNOTS",
        KnotSpec::QuasiUniformKnots => "QUASI_UNIFORM_KNOTS",
        KnotSpec::PiecewiseBezierKnots => "PIECEWISE_BEZIER_KNOTS",
        KnotSpec::Unspecified => "UNSPECIFIED",
    })
}

/// The coordinates of `p` in `sp`: refused in a parameter space unless z is 0.
fn coords(p: P3, sp: Space) -> Result<Param> {
    let [x, y, z] = p;
    match sp {
        Space::Model => Ok(reals(&p)),
        Space::Parameter(_) if z == 0.0 => Ok(reals(&[x, y])),
        Space::Parameter(_) => refuse(NoPart42Form::OffParameterPlane),
    }
}

/// A `CARTESIAN_POINT` at `p`, in millimetres.
pub fn point(w: &mut Writer, p: P3) -> Result<u64> {
    point_in(w, p, Space::Model)
}

fn point_in(w: &mut Writer, p: P3, sp: Space) -> Result<u64> {
    let [x, y, z] = p;
    let [a, b, c] = sp.divisors(w.length_unit().mm());
    let c = coords([x / a, y / b, z / c], sp)?;
    w.add(Instance::simple("CARTESIAN_POINT", vec![s(), c]))
}

fn direction_in(w: &mut Writer, d: P3, sp: Space) -> Result<u64> {
    let c = coords(d, sp)?;
    w.add(Instance::simple("DIRECTION", vec![s(), c]))
}

/// A `DIRECTION` in model space, its ratios as given.
pub fn direction(w: &mut Writer, d: P3) -> Result<u64> {
    direction_in(w, d, Space::Model)
}

/// A `VECTOR`: its orientation, and its magnitude in the unit of `sp` (its magnitude times its unit
/// factor, which must be the same for every component of `sp`). Where the two numbers of a
/// parameter space are not in the same unit, one slanted there has another orientation in the file.
fn vector_in(w: &mut Writer, v: &Vector, sp: Space) -> Result<u64> {
    let [a, b, c] = v.scale;
    if a != b || (sp == Space::Model && b != c) {
        return refuse(NoPart42Form::MixedUnitVector);
    }
    let (orientation, per) = match sp {
        Space::Model => (v.orientation, w.length_unit().mm()),
        Space::Parameter([pu, pv]) => match v.orientation {
            _ if pu == pv => (v.orientation, pu),
            [_, y, _] if y == 0.0 => (v.orientation, pu),
            [x, ..] if x == 0.0 => (v.orientation, pv),
            [x, y, z] => {
                // By the larger ratio first: they need not be of any size.
                let big = x.abs().max(y.abs());
                let (x, y) = (x / big, y / big);
                let long = (x * x + y * y).sqrt();
                let (x, y) = (x / long / pu, y / long / pv);
                let turned = (x * x + y * y).sqrt();
                ([x / turned, y / turned, z], 1.0 / turned)
            }
        },
    };
    let d = direction_in(w, orientation, sp)?;
    w.add(Instance::simple(
        "VECTOR",
        vec![s(), r(d), f(v.magnitude * a / per)],
    ))
}

fn placement_in(w: &mut Writer, p: &Placement, sp: Space) -> Result<u64> {
    let o = point_in(w, p.origin, sp)?;
    let x = match p.ref_direction {
        Some(d) => Some(direction_in(w, d, sp)?),
        None => None,
    };
    match sp {
        Space::Parameter(_) => {
            if p.axis.is_some() {
                return refuse(NoPart42Form::AxisInParameterSpace);
            }
            w.add(Instance::simple(
                "AXIS2_PLACEMENT_2D",
                vec![s(), r(o), opt_ref(x)],
            ))
        }
        Space::Model => {
            let z = match p.axis {
                Some(d) => Some(direction_in(w, d, sp)?),
                None => None,
            };
            w.add(Instance::simple(
                "AXIS2_PLACEMENT_3D",
                vec![s(), r(o), opt_ref(z), opt_ref(x)],
            ))
        }
    }
}

/// An `AXIS2_PLACEMENT_3D`, its origin in millimetres.
pub fn placement(w: &mut Writer, p: &Placement) -> Result<u64> {
    placement_in(w, p, Space::Model)
}

/// An `AXIS1_PLACEMENT`, its origin in millimetres.
pub fn axis1(w: &mut Writer, a: &Axis1) -> Result<u64> {
    let o = point(w, a.origin)?;
    let d = match a.direction {
        Some(d) => Some(direction(w, d)?),
        None => None,
    };
    w.add(Instance::simple(
        "AXIS1_PLACEMENT",
        vec![s(), r(o), opt_ref(d)],
    ))
}

/// A `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (`_NON_UNIFORM` where it has a second or third
/// scale), with an empty name and description: a replica's transformation, or an assembly
/// relationship's.
///
/// # Errors
///
/// As [`point`] and [`direction`].
pub fn operator(w: &mut Writer, o: &Operator) -> Result<u64> {
    let dir = |w: &mut Writer, d: Option<P3>| -> Result<Param> {
        Ok(opt_ref(match d {
            Some(d) => Some(direction(w, d)?),
            None => None,
        }))
    };
    let (a1, a2) = (dir(w, o.axis1)?, dir(w, o.axis2)?);
    let origin = point(w, o.origin)?;
    let a3 = dir(w, o.axis3)?;
    let scale = |k: Option<f64>| k.map_or(Param::Unset, f);
    let mut params = vec![s(), s(), a1, a2, r(origin), scale(o.scale), a3];
    let name = if o.scale2.is_some() || o.scale3.is_some() {
        params.extend([scale(o.scale2), scale(o.scale3)]);
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM"
    } else {
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D"
    };
    w.add(Instance::simple(name, params))
}

/// A 3D curve.
pub fn curve(w: &mut Writer, c: &Curve) -> Result<u64> {
    curve_in(w, c, Space::Model)
}

fn curve_in(w: &mut Writer, c: &Curve, sp: Space) -> Result<u64> {
    match c {
        Curve::Line { origin, vector } => {
            let p = point_in(w, *origin, sp)?;
            let v = vector_in(w, vector, sp)?;
            w.add(Instance::simple("LINE", vec![s(), r(p), r(v)]))
        }
        Curve::Circle { position, radius } => {
            let radius = sp.radius(w, *radius)?;
            let p = placement_in(w, position, sp)?;
            w.add(Instance::simple("CIRCLE", vec![s(), r(p), radius]))
        }
        Curve::Ellipse {
            position,
            semi_axis_1,
            semi_axis_2,
        } => {
            let (a, b) = (sp.radius(w, *semi_axis_1)?, sp.radius(w, *semi_axis_2)?);
            let p = placement_in(w, position, sp)?;
            w.add(Instance::simple("ELLIPSE", vec![s(), r(p), a, b]))
        }
        Curve::Hyperbola {
            position,
            semi_axis,
            semi_imag_axis,
        } => {
            let (a, b) = (sp.radius(w, *semi_axis)?, sp.radius(w, *semi_imag_axis)?);
            let p = placement_in(w, position, sp)?;
            w.add(Instance::simple("HYPERBOLA", vec![s(), r(p), a, b]))
        }
        Curve::Parabola {
            position,
            focal_dist,
        } => {
            let focal = sp.radius(w, *focal_dist)?;
            let p = placement_in(w, position, sp)?;
            w.add(Instance::simple("PARABOLA", vec![s(), r(p), focal]))
        }
        Curve::BSpline(b) => bspline_curve(w, b, sp),
        Curve::Polyline(pts) => {
            let mut ids = Vec::new();
            for p in pts {
                ids.push(r(point_in(w, *p, sp)?));
            }
            w.add(Instance::simple("POLYLINE", vec![s(), list(ids)]))
        }
        Curve::Trimmed {
            basis,
            trim_1,
            trim_2,
            sense,
            preference,
        } => {
            let b = curve_in(w, basis, sp)?;
            let t1 = trims(w, trim_1, sp)?;
            let t2 = trims(w, trim_2, sp)?;
            let pref = e(match preference {
                TrimPreference::Cartesian => "CARTESIAN",
                TrimPreference::Parameter => "PARAMETER",
                TrimPreference::Unspecified => "UNSPECIFIED",
            });
            w.add(Instance::simple(
                "TRIMMED_CURVE",
                vec![s(), r(b), t1, t2, boolean(*sense), pref],
            ))
        }
        Curve::SurfaceCurve { .. } | Curve::OffsetCurve3d { .. } | Curve::Replica { .. }
            if sp != Space::Model =>
        {
            refuse(NoPart42Form::SpaceCurveInParameterSpace)
        }
        Curve::SurfaceCurve {
            kind,
            curve_3d,
            associated,
            master,
        } => {
            let c3 = curve_in(w, curve_3d, Space::Model)?;
            let mut items = Vec::new();
            for a in associated {
                items.push(r(match a {
                    Associated::Pcurve(pc) => pcurve(w, pc)?,
                    Associated::Surface(sf) => surface(w, sf)?,
                    Associated::Unread(_) => return refuse(NoPart42Form::UnreadGeometry),
                }));
            }
            let name = match kind {
                SurfaceCurveKind::Surface => "SURFACE_CURVE",
                SurfaceCurveKind::Seam => "SEAM_CURVE",
                SurfaceCurveKind::Intersection => "INTERSECTION_CURVE",
                SurfaceCurveKind::BoundedSurface => "BOUNDED_SURFACE_CURVE",
            };
            let m = e(match master {
                PreferredRep::Curve3d => "CURVE_3D",
                PreferredRep::PcurveS1 => "PCURVE_S1",
                PreferredRep::PcurveS2 => "PCURVE_S2",
            });
            w.add(Instance::simple(name, vec![s(), r(c3), list(items), m]))
        }
        Curve::OffsetCurve3d {
            basis,
            distance,
            self_intersect,
            ref_direction,
        } => {
            let b = curve_in(w, basis, Space::Model)?;
            let d = direction(w, *ref_direction)?;
            w.add(Instance::simple(
                "OFFSET_CURVE_3D",
                vec![
                    s(),
                    r(b),
                    length(w, *distance),
                    logical(*self_intersect),
                    r(d),
                ],
            ))
        }
        Curve::Replica {
            parent,
            transformation,
        } => {
            let c = curve_in(w, parent, Space::Model)?;
            let t = operator(w, transformation)?;
            w.add(Instance::simple("CURVE_REPLICA", vec![s(), r(c), r(t)]))
        }
    }
}

/// A `PCURVE`: its surface, a `DEFINITIONAL_REPRESENTATION` of its 2D curve in the 2D
/// parameter-space context, and the pcurve.
pub fn pcurve(w: &mut Writer, pc: &Pcurve) -> Result<u64> {
    let surf = surface(w, &pc.surface)?;
    let sp = Space::of(w, &pc.surface);
    let c2 = curve_in(w, &pc.curve, sp)?;
    let ctx = pcurve_context(w)?;
    let rep = pcurve_item(w, c2, ctx)?;
    w.add(Instance::simple("PCURVE", vec![s(), r(surf), r(rep)]))
}

/// The `DEFINITIONAL_REPRESENTATION` of 2D curve `#c2` in context `#ctx`.
fn pcurve_item(w: &mut Writer, c2: u64, ctx: u64) -> Result<u64> {
    w.add(Instance::simple(
        "DEFINITIONAL_REPRESENTATION",
        vec![s(), list(vec![r(c2)]), r(ctx)],
    ))
}

/// The 2D parameter-space context pcurves refer to (written once: [`Writer::add`] shares it).
fn pcurve_context(w: &mut Writer) -> Result<u64> {
    w.add(Instance::complex(vec![
        Record::new("GEOMETRIC_REPRESENTATION_CONTEXT", vec![Param::Int(2)]),
        Record::new("PARAMETRIC_REPRESENTATION_CONTEXT", vec![]),
        Record::new(
            "REPRESENTATION_CONTEXT",
            vec![Param::Str("2D SPACE".into()), s()],
        ),
    ]))
}

fn trims(w: &mut Writer, t: &[Trim], sp: Space) -> Result<Param> {
    let mut items = Vec::new();
    for t in t {
        items.push(match t {
            Trim::Point(p) => r(point_in(w, *p, sp)?),
            Trim::Parameter(x) => Param::typed("PARAMETER_VALUE", f(*x)),
        });
    }
    Ok(list(items))
}

fn bspline_curve(w: &mut Writer, b: &BSplineCurve, sp: Space) -> Result<u64> {
    let mut ctrl = Vec::with_capacity(b.points.len());
    for p in &b.points {
        ctrl.push(point_in(w, *p, sp)?);
    }
    bspline_curve_on(w, b, ctrl)
}

/// The B-spline curve `b` on the `CARTESIAN_POINT`s `points`, those of `b.points` in their order:
/// for a caller that writes the points itself, a few at a time. [`curve`] writes the same.
///
/// # Errors
/// As [`curve`].
pub fn bspline_curve_on(w: &mut Writer, b: &BSplineCurve, points: Vec<u64>) -> Result<u64> {
    let ctrl = points.into_iter().map(r).collect();
    let common = vec![
        Param::Int(b.degree as i64),
        list(ctrl),
        curve_form(b.form),
        logical(b.closed),
        logical(b.self_intersect),
    ];
    let knots = vec![
        ints(&b.multiplicities),
        reals(&b.knots),
        knot_spec(b.knot_spec),
    ];
    match &b.weights {
        None => {
            let mut p = vec![s()];
            p.extend(common);
            p.extend(knots);
            w.add(Instance::simple("B_SPLINE_CURVE_WITH_KNOTS", p))
        }
        Some(wt) => w.add(Instance::complex(vec![
            Record::new("BOUNDED_CURVE", vec![]),
            Record::new("B_SPLINE_CURVE", common),
            Record::new("B_SPLINE_CURVE_WITH_KNOTS", knots),
            Record::new("CURVE", vec![]),
            Record::new("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            Record::new("RATIONAL_B_SPLINE_CURVE", vec![reals(wt)]),
            Record::new("REPRESENTATION_ITEM", vec![s()]),
        ])),
    }
}

/// A surface.
pub fn surface(w: &mut Writer, sf: &Surface) -> Result<u64> {
    match sf {
        Surface::Plane { position } => {
            let p = placement(w, position)?;
            w.add(Instance::simple("PLANE", vec![s(), r(p)]))
        }
        Surface::Cylinder { position, radius } => {
            let p = placement(w, position)?;
            w.add(Instance::simple(
                "CYLINDRICAL_SURFACE",
                vec![s(), r(p), length(w, *radius)],
            ))
        }
        Surface::Cone {
            position,
            radius,
            semi_angle,
        } => {
            let p = placement(w, position)?;
            w.add(Instance::simple(
                "CONICAL_SURFACE",
                vec![s(), r(p), length(w, *radius), f(*semi_angle)],
            ))
        }
        Surface::Sphere { position, radius } => {
            let p = placement(w, position)?;
            w.add(Instance::simple(
                "SPHERICAL_SURFACE",
                vec![s(), r(p), length(w, *radius)],
            ))
        }
        Surface::Torus {
            position,
            major_radius,
            minor_radius,
        } => {
            let p = placement(w, position)?;
            w.add(Instance::simple(
                "TOROIDAL_SURFACE",
                vec![
                    s(),
                    r(p),
                    length(w, *major_radius),
                    length(w, *minor_radius),
                ],
            ))
        }
        Surface::DegenerateTorus {
            position,
            major_radius,
            minor_radius,
            select_outer,
        } => {
            let p = placement(w, position)?;
            w.add(Instance::simple(
                "DEGENERATE_TOROIDAL_SURFACE",
                vec![
                    s(),
                    r(p),
                    length(w, *major_radius),
                    length(w, *minor_radius),
                    boolean(*select_outer),
                ],
            ))
        }
        Surface::BSpline(b) => bspline_surface(w, b),
        Surface::Revolution { profile, axis } => {
            let c = curve(w, profile)?;
            let a = axis1(w, axis)?;
            w.add(Instance::simple(
                "SURFACE_OF_REVOLUTION",
                vec![s(), r(c), r(a)],
            ))
        }
        Surface::Extrusion { profile, vector } => {
            let c = curve(w, profile)?;
            let v = vector_in(w, vector, Space::Model)?;
            w.add(Instance::simple(
                "SURFACE_OF_LINEAR_EXTRUSION",
                vec![s(), r(c), r(v)],
            ))
        }
        Surface::Offset {
            basis,
            distance,
            self_intersect,
        } => {
            let b = surface(w, basis)?;
            w.add(Instance::simple(
                "OFFSET_SURFACE",
                vec![s(), r(b), length(w, *distance), logical(*self_intersect)],
            ))
        }
        Surface::RectangularTrimmed {
            basis,
            u1,
            u2,
            v1,
            v2,
            u_sense,
            v_sense,
        } => {
            let b = surface(w, basis)?;
            let (ku, kv) = param_kinds(basis);
            let (u, v) = (factor(w, ku), factor(w, kv));
            w.add(Instance::simple(
                "RECTANGULAR_TRIMMED_SURFACE",
                vec![
                    s(),
                    r(b),
                    f(*u1 / u),
                    f(*u2 / u),
                    f(*v1 / v),
                    f(*v2 / v),
                    boolean(*u_sense),
                    boolean(*v_sense),
                ],
            ))
        }
        Surface::Replica {
            parent,
            transformation,
        } => {
            let p = surface(w, parent)?;
            let t = operator(w, transformation)?;
            w.add(Instance::simple("SURFACE_REPLICA", vec![s(), r(p), r(t)]))
        }
    }
}

fn bspline_surface(w: &mut Writer, b: &BSplineSurface) -> Result<u64> {
    let mut rows = Vec::new();
    for row in &b.points {
        let mut ids = Vec::new();
        for p in row {
            ids.push(r(point(w, *p)?));
        }
        rows.push(list(ids));
    }
    let common = vec![
        Param::Int(b.u_degree as i64),
        Param::Int(b.v_degree as i64),
        list(rows),
        surface_form(b.form),
        logical(b.u_closed),
        logical(b.v_closed),
        logical(b.self_intersect),
    ];
    let knots = vec![
        ints(&b.u_multiplicities),
        ints(&b.v_multiplicities),
        reals(&b.u_knots),
        reals(&b.v_knots),
        knot_spec(b.knot_spec),
    ];
    match &b.weights {
        None => {
            let mut p = vec![s()];
            p.extend(common);
            p.extend(knots);
            w.add(Instance::simple("B_SPLINE_SURFACE_WITH_KNOTS", p))
        }
        Some(wt) => w.add(Instance::complex(vec![
            Record::new("BOUNDED_SURFACE", vec![]),
            Record::new("B_SPLINE_SURFACE", common),
            Record::new("B_SPLINE_SURFACE_WITH_KNOTS", knots),
            Record::new("GEOMETRIC_REPRESENTATION_ITEM", vec![]),
            Record::new(
                "RATIONAL_B_SPLINE_SURFACE",
                vec![list(wt.iter().map(|row| reals(row)).collect())],
            ),
            Record::new("REPRESENTATION_ITEM", vec![s()]),
            Record::new("SURFACE", vec![]),
        ])),
    }
}
