// Written for solidcorex. Apache-2.0.
//! The solids a file gives by their construction alone, not by their faces: the primitives of
//! ISO 10303-42 (`block`, `right_circular_cylinder`, ...), the areas and faces swept along a
//! line or round an axis (`extruded_area_solid`, ...), discs swept along a curve
//! (`swept_disk_solid`), copies (`solid_replica`), and the solids of trees (`csg_solid`) with the
//! half spaces that stand in them, read into [`Solid`].
//!
//! What the data alone refuses is refused here: a size that is not above zero, sizes that
//! contradict one another. A size too small for a body, directions that make no frame, how a
//! swept area lies to its axis, and a curve that no disc is swept along are the kernel's to refuse.

use std::f64::consts::TAU;

use super::super::geom::{Axis1, BoxDomain, Placement, Solid, SolidOperator, Swept};
use super::{Fields, MAX_SEMI_ANGLE, Reader, Result, entity, invalid, positive, unsupported};
use crate::error::{EntityCause, InvalidValue};
use crate::{P21Error, Param};

/// How far, in radians, an angle may be from a whole turn and be one: 360 degrees times a degree
/// written to six figures is less from it than this.
const WHOLE_TURN: f64 = 1e-5;

/// What the root of a tree may be (`csg_select`): the primitives, those read here first, and the
/// result of an operation. Any other solid stands in a tree only as an operand.
const ROOTS: [&str; 14] = [
    "BLOCK",
    "RIGHT_ANGULAR_WEDGE",
    "RIGHT_CIRCULAR_CONE",
    "RIGHT_CIRCULAR_CYLINDER",
    "SPHERE",
    "TORUS",
    "BOOLEAN_RESULT",
    "CONVEX_HEXAHEDRON",
    "CYCLIDE_SEGMENT_SOLID",
    "ECCENTRIC_CONE",
    "ELLIPSOID",
    "FACETED_PRIMITIVE",
    "RECTANGULAR_PYRAMID",
    "TETRAHEDRON",
];

/// What stands in a tree and is no solid by the schema.
const OPERANDS_ONLY: [&str; 3] = ["BOOLEAN_RESULT", "BOXED_HALF_SPACE", "HALF_SPACE_SOLID"];

impl Reader<'_> {
    /// The solid `#id`, one given by its construction.
    ///
    /// # Errors
    ///
    /// The solid's fault, or that of what it is placed by; [`Unsupported`] for an entity of
    /// another kind. The root of a tree and the parent of a copy are not read, only told to be one;
    /// of the operands of an operation, the surface of a half space and the curve a disc is swept
    /// along only the ids are.
    ///
    /// [`Unsupported`]: crate::P21Error::Unsupported
    pub fn solid(&self, id: u64) -> Result<Solid> {
        let e = entity(self.ex, id)?;
        let f = Fields::of(id, e);
        let size = |i: usize| {
            let size = self.length(f, i)?;
            positive(id, size, InvalidValue::SolidSize)
        };
        match e.name() {
            // (name, position, x, y, z)
            "BLOCK" => Ok(Solid::Block {
                size: [size(2)?, size(3)?, size(4)?],
                position: self.placed(f)?,
            }),
            // (name, position, height, radius)
            "RIGHT_CIRCULAR_CYLINDER" => Ok(Solid::Cylinder {
                height: size(2)?,
                radius: size(3)?,
                position: self.about(f)?,
            }),
            // (name, position, height, radius, semi_angle)
            "RIGHT_CIRCULAR_CONE" => {
                let height = size(2)?;
                let radius = self.length(f, 3)?;
                let semi_angle = self.angle(f, 4)?;
                // Of no semi-angle it is the cylinder the same numbers give, as a
                // `CONICAL_SURFACE` of none is; without a radius too it is a line.
                let shape = radius >= 0.0
                    && (0.0..MAX_SEMI_ANGLE).contains(&semi_angle)
                    && (radius > 0.0 || semi_angle > 0.0);
                if !shape {
                    return invalid(id, InvalidValue::SolidCone);
                }
                Ok(Solid::Cone {
                    height,
                    radius,
                    semi_angle,
                    position: self.about(f)?,
                })
            }
            // (name, radius, centre)
            "SPHERE" => Ok(Solid::Sphere {
                radius: size(1)?,
                centre: self.point(f.reference(2)?).map_err(|e| e.within(id))?,
            }),
            // (name, position, major_radius, minor_radius)
            "TORUS" => {
                let (major_radius, minor_radius) = (size(2)?, size(3)?);
                if major_radius <= minor_radius {
                    return invalid(id, InvalidValue::SolidTorus);
                }
                Ok(Solid::Torus {
                    major_radius,
                    minor_radius,
                    position: self.about(f)?,
                })
            }
            // (name, position, x, y, z, ltx)
            "RIGHT_ANGULAR_WEDGE" => {
                let size = [size(2)?, size(3)?, size(4)?];
                let ltx = self.length(f, 5)?;
                if !(0.0..size[0]).contains(&ltx) {
                    return invalid(id, InvalidValue::SolidWedge);
                }
                Ok(Solid::Wedge {
                    size,
                    ltx,
                    position: self.placed(f)?,
                })
            }
            // (name, swept_area or swept_face, extruded_direction, depth)
            name @ ("EXTRUDED_AREA_SOLID" | "EXTRUDED_FACE_SOLID") => Ok(Solid::Extruded {
                depth: size(3)?,
                direction: self.direction(f.reference(2)?).map_err(|e| e.within(id))?,
                swept: swept(name, f.reference(1)?),
            }),
            // (name, swept_area or swept_face, axis, angle)
            name @ ("REVOLVED_AREA_SOLID" | "REVOLVED_FACE_SOLID") => {
                let written = self.angle(f, 3)?;
                let whole = (written - TAU).abs() <= WHOLE_TURN;
                let angle = if whole { TAU } else { written };
                if !(angle > 0.0 && angle <= TAU) {
                    return invalid(id, InvalidValue::SolidTurn);
                }
                Ok(Solid::Revolved {
                    angle,
                    written,
                    axis: self.axis1(f.reference(2)?).map_err(|e| e.within(id))?,
                    swept: swept(name, f.reference(1)?),
                })
            }
            // (name, directrix, radius, inner_radius, start_param, end_param)
            "SWEPT_DISK_SOLID" => {
                let radius = size(2)?;
                let inner_radius = match f.get(3) {
                    Some(Param::Unset) => None,
                    _ => Some(size(3)?),
                };
                if inner_radius.is_some_and(|inner| inner >= radius) {
                    return invalid(id, InvalidValue::SolidRing);
                }
                let span = [f.num(4)?, f.num(5)?];
                if span[0] >= span[1] {
                    return invalid(id, InvalidValue::SolidSpan);
                }
                Ok(Solid::SweptDisk {
                    directrix: f.reference(1)?,
                    radius,
                    inner_radius,
                    span,
                })
            }
            // (name, tree_root_expression)
            "CSG_SOLID" => {
                let root = f.reference(1)?;
                let of = entity(self.ex, root).map_err(|e| e.within(id))?;
                if !ROOTS.contains(&of.name()) {
                    let why = EntityCause::WrongType {
                        expected: "a primitive or a BOOLEAN_RESULT",
                        found: of.name().to_owned(),
                    };
                    return Err(P21Error::entity(root, why).within(id));
                }
                Ok(Solid::Csg { root })
            }
            // (name, parent_solid, transformation)
            "SOLID_REPLICA" => {
                let parent = f.reference(1)?;
                let of = entity(self.ex, parent).map_err(|e| e.within(id))?;
                if OPERANDS_ONLY.contains(&of.name()) {
                    let why = EntityCause::WrongType {
                        expected: "a solid",
                        found: of.name().to_owned(),
                    };
                    return Err(P21Error::entity(parent, why).within(id));
                }
                let by = crate::product::operator(self.ex, f.reference(2)?, self.units);
                Ok(Solid::Replica {
                    parent,
                    transformation: by.map_err(|e| e.within(id))?,
                })
            }
            // (name, base_surface, agreement_flag)
            "HALF_SPACE_SOLID" => Ok(Solid::HalfSpace {
                base: f.reference(1)?,
                agreement: f.boolean(2)?,
                enclosure: None,
            }),
            // (name, base_surface, agreement_flag, enclosure)
            "BOXED_HALF_SPACE" => {
                let enclosure = f.reference(3)?;
                let enclosure = self.box_domain(enclosure).map_err(|e| e.within(id))?;
                Ok(Solid::HalfSpace {
                    base: f.reference(1)?,
                    agreement: f.boolean(2)?,
                    enclosure: Some(enclosure),
                })
            }
            // (name, operator, first_operand, second_operand)
            "BOOLEAN_RESULT" => {
                let operator = match f.enumeration(1) {
                    Some("UNION") => SolidOperator::Union,
                    Some("INTERSECTION") => SolidOperator::Intersection,
                    Some("DIFFERENCE") => SolidOperator::Difference,
                    _ => return Err(f.bad(1, "UNION, INTERSECTION or DIFFERENCE")),
                };
                Ok(Solid::Boolean {
                    operator,
                    first: f.reference(2)?,
                    second: f.reference(3)?,
                })
            }
            name => Err(unsupported(id, name)),
        }
    }

    /// The `BOX_DOMAIN` `#id`: (corner, xlength, ylength, zlength).
    fn box_domain(&self, id: u64) -> Result<BoxDomain> {
        let e = entity(self.ex, id)?;
        if e.name() != "BOX_DOMAIN" {
            let why = EntityCause::WrongType {
                expected: "BOX_DOMAIN",
                found: e.name().to_owned(),
            };
            return Err(P21Error::entity(id, why));
        }
        let f = Fields::of(id, e);
        let size = |i: usize| positive(id, self.length(f, i)?, InvalidValue::SolidSize);
        Ok(BoxDomain {
            size: [size(1)?, size(2)?, size(3)?],
            corner: self.point(f.reference(0)?).map_err(|e| e.within(id))?,
        })
    }

    /// The `AXIS2_PLACEMENT_3D` that a solid's second attribute is.
    fn placed(&self, f: Fields<'_>) -> Result<Placement> {
        self.placement(f.reference(1)?).map_err(|e| e.within(f.id))
    }

    /// The `AXIS1_PLACEMENT` that a solid's second attribute is.
    fn about(&self, f: Fields<'_>) -> Result<Axis1> {
        self.axis1(f.reference(1)?).map_err(|e| e.within(f.id))
    }
}

/// What the solid of the entity type `name` is swept from: `#id`.
fn swept(name: &str, id: u64) -> Swept {
    if name.contains("_FACE_") {
        Swept::Face(id)
    } else {
        Swept::Area(id)
    }
}
