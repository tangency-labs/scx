// Written for solidcorex. Apache-2.0.
//! What an entity of the geometry or topology holds, attribute by attribute (ISO 10303-42).
//!
//! A style in the context of a body is for what that body holds. A reference where another
//! kind belongs, a face as a shell's name or as an axis, would give another body's face this
//! body's style. So a reference is followed only from an attribute of [`row`], and only to a
//! kind that belongs there. That it may still be another body's is not asked.

use scx_p21::product::operator_attributes;
use scx_p21::{Exchange, Instance, Param, Record};

use crate::geom::refined;
use crate::{tessellated, unused};

/// The kinds of entity the attributes tell apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Point,
    Cartesian,
    Direction,
    Vector,
    Placement,
    Axis1,
    Axis2,
    Operator,
    Curve,
    /// A curve in the parameters of a surface.
    Pcurve,
    /// A segment of a composite curve.
    Segment,
    Surface,
    /// A `CURVE_BOUNDED_SURFACE`, the only one a solid is swept from.
    Area,
    /// A patch of a composite surface.
    Patch,
    /// Any representation; a file may write one apart from its kind.
    Listing,
    /// The representation of a curve in a surface's parameters.
    Definition,
    /// What a view volume or a symbol is given by.
    Frame,
    /// The window of a view volume.
    Window,
    Vertex,
    Edge,
    EdgeSet,
    Path,
    Loop,
    EdgeLoop,
    VertexLoop,
    Bound,
    Face,
    /// A set of faces, open or closed: the import builds a solid of either.
    Shell,
    VertexShell,
    Primitive,
    Solid,
    /// A body made of shells.
    Body,
}

impl Class {
    /// Whether what is of this kind is of kind `other` too.
    fn is(self, other: Self) -> bool {
        let general: &[Self] = match self {
            Self::Cartesian => &[Self::Point],
            Self::Axis1 | Self::Axis2 => &[Self::Placement],
            Self::Pcurve => &[Self::Curve],
            Self::Area => &[Self::Surface],
            Self::Definition => &[Self::Listing],
            Self::EdgeLoop => &[Self::Loop, Self::Path],
            Self::VertexLoop => &[Self::Loop],
            _ => &[],
        };
        self == other || general.contains(&other)
    }
}

/// An entity type: its attributes, and those it inherits by the type above it.
#[derive(Clone, Copy)]
struct Row {
    class: Class,
    /// The type it inherits attributes from, [`ITEM`], [`LABELS`], or nothing.
    above: &'static str,
    /// For each attribute of its own, in the file's order, the kinds that belong there.
    own: &'static [&'static [Class]],
}

/// Above an entity whose one inherited attribute is the name of a representation item.
const ITEM: &str = "REPRESENTATION_ITEM";

/// Above a transformation operator, which has one to three labels before its own attributes, as
/// the file has it ([`operator_attributes`]).
const LABELS: &str = "FUNCTIONALLY_DEFINED_TRANSFORMATION";

/// The table. An entity that has no row holds nothing: a mapped item's geometry, for one, is
/// its source and not a part of it.
fn row(name: &str) -> Option<Row> {
    use Class::{
        Area, Axis1, Axis2, Body, Bound, Cartesian, Curve, Definition, Direction, Edge, EdgeLoop,
        EdgeSet, Face, Frame, Listing, Loop, Operator, Patch, Path, Pcurve, Placement, Point,
        Primitive, Segment, Shell, Solid, Surface, Vector, Vertex, VertexLoop, VertexShell, Window,
    };
    const NO: &[Class] = &[];
    let (class, above, own): (Class, &str, &[&[Class]]) = match name {
        // Points, directions and what places others.
        "CARTESIAN_POINT" => (Cartesian, ITEM, &[NO]),
        "DIRECTION" => (Direction, ITEM, &[NO]),
        "VECTOR" => (Vector, ITEM, &[&[Direction], NO]),
        "POINT_ON_CURVE" => (Point, ITEM, &[&[Curve], NO]),
        "POINT_ON_SURFACE" => (Point, ITEM, &[&[Surface], NO, NO]),
        "POINT_REPLICA" => (Point, ITEM, &[&[Point], &[Operator]]),
        "DEGENERATE_PCURVE" => (Point, ITEM, &[&[Surface], &[Definition]]),
        "EVALUATED_DEGENERATE_PCURVE" => (Point, "DEGENERATE_PCURVE", &[&[Cartesian]]),
        "PLACEMENT" => (Placement, ITEM, &[&[Cartesian]]),
        "AXIS1_PLACEMENT" => (Axis1, "PLACEMENT", &[&[Direction]]),
        "AXIS2_PLACEMENT_2D" => (Axis2, "PLACEMENT", &[&[Direction]]),
        "AXIS2_PLACEMENT_3D" => (Axis2, "PLACEMENT", &[&[Direction], &[Direction]]),
        "CARTESIAN_TRANSFORMATION_OPERATOR" => (
            Operator,
            LABELS,
            &[&[Direction], &[Direction], &[Cartesian], NO],
        ),
        "CARTESIAN_TRANSFORMATION_OPERATOR_2D" => {
            (Operator, "CARTESIAN_TRANSFORMATION_OPERATOR", &[])
        }
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D" => (
            Operator,
            "CARTESIAN_TRANSFORMATION_OPERATOR",
            &[&[Direction]],
        ),
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM" => {
            (Operator, "CARTESIAN_TRANSFORMATION_OPERATOR_3D", &[NO, NO])
        }

        // Curves.
        "CURVE" | "BOUNDED_CURVE" => (Curve, ITEM, &[]),
        "LINE" => (Curve, ITEM, &[&[Cartesian], &[Vector]]),
        "CONIC" => (Curve, ITEM, &[&[Axis2]]),
        "CIRCLE" | "PARABOLA" => (Curve, "CONIC", &[NO]),
        "ELLIPSE" | "HYPERBOLA" => (Curve, "CONIC", &[NO, NO]),
        "POLYLINE" => (Curve, ITEM, &[&[Cartesian]]),
        "B_SPLINE_CURVE" => (Curve, ITEM, &[NO, &[Cartesian], NO, NO, NO]),
        "B_SPLINE_CURVE_WITH_KNOTS" => (Curve, "B_SPLINE_CURVE", &[NO, NO, NO]),
        "BEZIER_CURVE" | "QUASI_UNIFORM_CURVE" | "UNIFORM_CURVE" => (Curve, "B_SPLINE_CURVE", &[]),
        "RATIONAL_B_SPLINE_CURVE" => (Curve, "B_SPLINE_CURVE", &[NO]),
        "TRIMMED_CURVE" => (Curve, ITEM, &[&[Curve], &[Cartesian], &[Cartesian], NO, NO]),
        refined::LOCAL_CURVE => (Curve, ITEM, &[NO, NO, &[Cartesian], NO, NO, NO, NO, NO]),
        refined::RATIONAL_CURVE => (Curve, refined::LOCAL_CURVE, &[NO]),
        "COMPOSITE_CURVE" => (Curve, ITEM, &[&[Segment], NO]),
        "BOUNDARY_CURVE" | "COMPOSITE_CURVE_ON_SURFACE" | "OUTER_BOUNDARY_CURVE" => {
            (Curve, "COMPOSITE_CURVE", &[])
        }
        "COMPOSITE_CURVE_SEGMENT" => (Segment, "", &[NO, NO, &[Curve]]),
        "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT" => (Segment, "COMPOSITE_CURVE_SEGMENT", &[NO]),
        "PCURVE" => (Pcurve, ITEM, &[&[Surface], &[Definition]]),
        "BOUNDED_PCURVE" => (Pcurve, "PCURVE", &[]),
        "SURFACE_CURVE" => (Curve, ITEM, &[&[Curve], &[Pcurve, Surface], NO]),
        "BOUNDED_SURFACE_CURVE" | "INTERSECTION_CURVE" | "SEAM_CURVE" => {
            (Curve, "SURFACE_CURVE", &[])
        }
        "OFFSET_CURVE_2D" => (Curve, ITEM, &[&[Curve], NO, NO]),
        "OFFSET_CURVE_3D" => (Curve, ITEM, &[&[Curve], NO, NO, &[Direction]]),
        "CURVE_REPLICA" => (Curve, ITEM, &[&[Curve], &[Operator]]),
        // Its name, its items and its context. The one item is a curve.
        "REPRESENTATION" => (Listing, "", &[NO, &[Curve], NO]),
        "DEFINITIONAL_REPRESENTATION" => (Definition, "REPRESENTATION", &[]),

        // Surfaces.
        "SURFACE" | "BOUNDED_SURFACE" => (Surface, ITEM, &[]),
        "ELEMENTARY_SURFACE" => (Surface, ITEM, &[&[Axis2]]),
        "PLANE" => (Surface, "ELEMENTARY_SURFACE", &[]),
        "CYLINDRICAL_SURFACE" | "SPHERICAL_SURFACE" => (Surface, "ELEMENTARY_SURFACE", &[NO]),
        "CONICAL_SURFACE" | "TOROIDAL_SURFACE" => (Surface, "ELEMENTARY_SURFACE", &[NO, NO]),
        "DEGENERATE_TOROIDAL_SURFACE" => (Surface, "TOROIDAL_SURFACE", &[NO]),
        "SWEPT_SURFACE" => (Surface, ITEM, &[&[Curve]]),
        "SURFACE_OF_LINEAR_EXTRUSION" => (Surface, "SWEPT_SURFACE", &[&[Vector]]),
        "SURFACE_OF_REVOLUTION" => (Surface, "SWEPT_SURFACE", &[&[Axis1]]),
        "B_SPLINE_SURFACE" => (Surface, ITEM, &[NO, NO, &[Cartesian], NO, NO, NO, NO]),
        "B_SPLINE_SURFACE_WITH_KNOTS" => (Surface, "B_SPLINE_SURFACE", &[NO; 5]),
        "BEZIER_SURFACE" | "QUASI_UNIFORM_SURFACE" | "UNIFORM_SURFACE" => {
            (Surface, "B_SPLINE_SURFACE", &[])
        }
        "RATIONAL_B_SPLINE_SURFACE" => (Surface, "B_SPLINE_SURFACE", &[NO]),
        refined::LOCAL => {
            const OWN: [&[Class]; 12] = {
                let mut own = [NO; 12];
                own[4] = &[Cartesian];
                own
            };
            (Surface, ITEM, &OWN)
        }
        refined::RATIONAL => (Surface, refined::LOCAL, &[NO]),
        "RECTANGULAR_TRIMMED_SURFACE" => (Surface, ITEM, &[&[Surface], NO, NO, NO, NO, NO, NO]),
        "CURVE_BOUNDED_SURFACE" => (Area, ITEM, &[&[Surface], &[Curve], NO]),
        "RECTANGULAR_COMPOSITE_SURFACE" => (Surface, ITEM, &[&[Patch]]),
        "SURFACE_PATCH" => (Patch, "", &[&[Surface], NO, NO, NO, NO]),
        "OFFSET_SURFACE" => (Surface, ITEM, &[&[Surface], NO, NO]),
        "SURFACE_REPLICA" => (Surface, ITEM, &[&[Surface], &[Operator]]),

        // The frames of views and symbols.
        "PLANAR_BOX" => (Window, ITEM, &[NO, NO, &[Axis2]]),
        "SYMBOL_TARGET" => (Frame, ITEM, &[&[Axis2], NO, NO]),
        "VIEW_VOLUME" => (
            Frame,
            "",
            &[NO, &[Cartesian], NO, NO, NO, NO, NO, NO, &[Window]],
        ),

        // Topology.
        "VERTEX" => (Vertex, ITEM, &[]),
        "VERTEX_POINT" => (Vertex, "VERTEX", &[&[Point]]),
        "EDGE" => (Edge, ITEM, &[&[Vertex], &[Vertex]]),
        "EDGE_CURVE" => (Edge, "EDGE", &[&[Curve], NO]),
        "SUBEDGE" => (Edge, "EDGE", &[&[Edge]]),
        "ORIENTED_EDGE" => (Edge, "EDGE", &[&[Edge], NO]),
        "SEAM_EDGE" => (Edge, "ORIENTED_EDGE", &[&[Pcurve]]),
        "CONNECTED_EDGE_SET" => (EdgeSet, ITEM, &[&[Edge]]),
        "LOOP" => (Loop, ITEM, &[]),
        "PATH" => (Path, ITEM, &[&[Edge]]),
        "EDGE_LOOP" => (EdgeLoop, "PATH", &[]),
        "OPEN_PATH" => (Path, "PATH", &[]),
        "ORIENTED_PATH" => (Path, "PATH", &[&[Path], NO]),
        "POLY_LOOP" => (Loop, ITEM, &[&[Cartesian]]),
        "VERTEX_LOOP" => (VertexLoop, ITEM, &[&[Vertex]]),
        "FACE_BOUND" => (Bound, ITEM, &[&[Loop], NO]),
        "FACE_OUTER_BOUND" => (Bound, "FACE_BOUND", &[]),
        "FACE" => (Face, ITEM, &[&[Bound]]),
        "FACE_SURFACE" => (Face, "FACE", &[&[Surface], NO]),
        "ADVANCED_FACE" => (Face, "FACE_SURFACE", &[]),
        "ORIENTED_FACE" => (Face, "FACE", &[&[Face], NO]),
        "VERTEX_SHELL" => (VertexShell, ITEM, &[&[VertexLoop]]),
        "CONNECTED_FACE_SET" => (Shell, ITEM, &[&[Face]]),
        "CLOSED_SHELL" | "OPEN_SHELL" => (Shell, "CONNECTED_FACE_SET", &[]),
        "ORIENTED_CLOSED_SHELL" | "ORIENTED_OPEN_SHELL" => {
            (Shell, "CONNECTED_FACE_SET", &[&[Shell], NO])
        }

        // Solids by construction.
        "BLOCK" => (Primitive, ITEM, &[&[Axis2], NO, NO, NO]),
        "RIGHT_CIRCULAR_CONE" => (Primitive, ITEM, &[&[Axis1], NO, NO, NO]),
        "RIGHT_ANGULAR_WEDGE" => (Primitive, ITEM, &[&[Axis2], NO, NO, NO, NO]),
        "RIGHT_CIRCULAR_CYLINDER" | "TORUS" => (Primitive, ITEM, &[&[Axis1], NO, NO]),
        "SPHERE" => (Primitive, ITEM, &[NO, &[Point]]),
        "SWEPT_AREA_SOLID" => (Solid, ITEM, &[&[Area]]),
        "EXTRUDED_AREA_SOLID" => (Solid, "SWEPT_AREA_SOLID", &[&[Direction], NO]),
        "REVOLVED_AREA_SOLID" => (Solid, "SWEPT_AREA_SOLID", &[&[Axis1], NO]),
        "SWEPT_FACE_SOLID" => (Solid, ITEM, &[&[Face]]),
        "EXTRUDED_FACE_SOLID" => (Solid, "SWEPT_FACE_SOLID", &[&[Direction], NO]),
        "REVOLVED_FACE_SOLID" => (Solid, "SWEPT_FACE_SOLID", &[&[Axis1], NO]),
        "SWEPT_DISK_SOLID" => (Solid, ITEM, &[&[Curve], NO, NO, NO, NO]),
        "CSG_SOLID" => (Solid, ITEM, &[&[Primitive]]),
        "SOLID_REPLICA" => (Solid, ITEM, &[&[Solid, Primitive], &[Operator]]),

        // Bodies of shells.
        "FACETED_BREP" => (Body, "MANIFOLD_SOLID_BREP", &[]),
        "BREP_WITH_VOIDS" => (Body, "MANIFOLD_SOLID_BREP", &[&[Shell]]),
        "FACE_BASED_SURFACE_MODEL" | "MANIFOLD_SOLID_BREP" => (Body, ITEM, &[&[Shell]]),
        "SHELL_BASED_SURFACE_MODEL" => (Body, ITEM, &[&[Shell, VertexShell]]),
        _ => return None,
    };
    Some(Row { class, above, own })
}

/// Whether the attributes the type inherits are derived from the one it turns. The file writes
/// `*` for them, and what else may stand there says nothing.
fn turned(name: &str) -> bool {
    name.starts_with("ORIENTED_")
}

/// The type and those above it, itself first, with the number of attributes that they inherit
/// from one another before the own ones of each; and what stands above them all.
fn chain(name: &str) -> (Vec<(&str, Row, usize)>, &'static str) {
    let mut out: Vec<(&str, Row, usize)> = Vec::new();
    let (mut next, mut top) = (name, "");
    while let Some(row) = row(next) {
        out.push((next, row, 0));
        top = row.above;
        next = top;
    }
    let mut before = 0;
    for (_, row, at) in out.iter_mut().rev() {
        *at = before;
        before += row.own.len();
    }
    (out, top)
}

/// The kind of an instance: that of the record whose kind is those of all others too.
fn class(e: &Instance) -> Option<Class> {
    let all = || e.records().iter().filter_map(|r| Some(row(&r.name)?.class));
    all().find(|one| all().all(|other| one.is(other)))
}

/// How many labels stand before the first attribute of [`chain`] in the record `r` of `e`, where
/// it has all `count` attributes of them; `None` where it has not.
fn labels(e: &Instance, r: &Record, top: &str, count: usize) -> Option<usize> {
    let len = r.params.len();
    match top {
        LABELS if !e.is_complex() && r.name.starts_with("CARTESIAN_TRANSFORMATION_OPERATOR_3D") => {
            Some(len - operator_attributes(e).len())
        }
        LABELS => len.checked_sub(count).filter(|n| (1..=3).contains(n)),
        _ => {
            let n = usize::from(top == ITEM);
            (!e.is_complex() || len == n + count).then_some(n)
        }
    }
}

/// The entities `e` holds: a mesh its items, geometry and topology what [`row`] says. A mesh's
/// link to exact geometry is none of its items.
pub(super) fn contents(ex: &Exchange, e: &Instance) -> Vec<u64> {
    if tessellated::is_item(e) {
        return tessellated::items_of(e)
            .iter()
            .filter_map(Param::as_ref_id)
            .filter(|&id| ex.get(id).is_some_and(tessellated::is_item))
            .collect();
    }
    let mut out = Vec::new();
    if class(e).is_none() {
        return out;
    }
    // What a turned type inherits is derived, whichever record it stands in.
    let mut derived = Vec::new();
    for r in e.records() {
        let (chain, _) = chain(&r.name);
        let above = chain.iter().skip_while(|(name, ..)| !turned(name)).skip(1);
        derived.extend(above.map(|&(name, ..)| name));
    }
    let mut follow = |params: &[Param], name: &str, row: &Row, before: usize| {
        if derived.contains(&name) {
            return;
        }
        for (p, kinds) in params.iter().skip(before).zip(row.own) {
            if kinds.is_empty() {
                continue;
            }
            let held = |id: &u64| {
                let child = ex.get(*id).and_then(class);
                child.is_some_and(|c| kinds.iter().any(|&k| c.is(k)))
            };
            out.extend(unused::refs(p).filter(held));
        }
    };
    for r in e.records() {
        let (chain, top) = chain(&r.name);
        let Some((name, own, before)) = chain.first() else {
            continue;
        };
        // A record of a complex instance has its own attributes. The readers of faces and shells
        // take one with all of them, as in a simple instance, so such a record is read as one.
        if let Some(labels) = labels(e, r, top, before + own.own.len()) {
            for (name, row, before) in chain.iter().rev() {
                follow(&r.params, name, row, labels + before);
            }
        } else if r.params.len() == own.own.len() {
            follow(&r.params, name, own, 0);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use super::*;

    /// One of each kind of topology and solid, with the geometry they need.
    const SHARED: &str = "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=AXIS2_PLACEMENT_3D('',#1,#2,$);
#4=PLANE('',#3);
#5=VERTEX_POINT('',#1);
#6=EDGE_CURVE('',#5,#5,$,.T.);
#7=EDGE_LOOP('',(#6));
#8=FACE_BOUND('',#7,.T.);
#9=ADVANCED_FACE('',(#8),#4,.T.);
#10=OPEN_SHELL('',(#9));
#11=BLOCK('',#3,1.,1.,1.);
#12=EXTRUDED_FACE_SOLID('',#9,#2,1.);
#13=MAPPED_ITEM('',$,#3);
#14=MANIFOLD_SOLID_BREP('',#10);
#15=CURVE_BOUNDED_SURFACE('',#4,(#16),.F.);
#16=CIRCLE('',#3,1.);
#17=REPRESENTATION('',(#16),$);
#18=DEFINITIONAL_REPRESENTATION('',(#16),$);
#19=AXIS1_PLACEMENT('',#1,#2);
";

    /// What each of `entities` holds, in a file that has [`SHARED`] too.
    fn held(entities: &[String]) -> Vec<Vec<u64>> {
        let mut data = SHARED.to_owned();
        for (id, entity) in (20..).zip(entities) {
            writeln!(data, "#{id}={entity};").unwrap();
        }
        let text = format!(
            "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;
{data}ENDSEC;END-ISO-10303-21;"
        );
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let ids = 20..20 + entities.len() as u64;
        ids.map(|id| contents(&ex, ex.get(id).unwrap())).collect()
    }

    /// The names the import knows as geometry, topology or a body, but for mapped ones.
    fn names() -> Vec<&'static str> {
        let bodies = [
            "BREP_WITH_VOIDS",
            "FACETED_BREP",
            "FACE_BASED_SURFACE_MODEL",
            "MANIFOLD_SOLID_BREP",
            "SHELL_BASED_SURFACE_MODEL",
        ];
        let mapped = [
            "MAPPED_ITEM",
            "REPRESENTATION_MAP",
            "SYMBOL_REPRESENTATION_MAP",
        ];
        let known = unused::CURVES.iter().chain(&unused::SURFACES);
        let known = known.chain(&unused::THROUGH).chain(&bodies).copied();
        known.filter(|name| !mapped.contains(name)).collect()
    }

    #[test]
    fn every_known_entity_has_its_row() {
        for name in names() {
            assert!(row(name).is_some(), "{name}");
            assert!(["", ITEM, LABELS].contains(&chain(name).1), "{name}");
        }
    }

    /// Topology and solids in every place of every entity: each comes in by the attributes
    /// listed here and by no other.
    #[test]
    fn topology_and_solids_come_in_by_their_own_attributes_alone() {
        let faces = [
            ("CLOSED_SHELL", 1),
            ("CONNECTED_FACE_SET", 1),
            ("OPEN_SHELL", 1),
        ];
        let shells = [
            ("BREP_WITH_VOIDS", 1),
            ("BREP_WITH_VOIDS", 2),
            ("FACETED_BREP", 1),
            ("FACE_BASED_SURFACE_MODEL", 1),
            ("MANIFOLD_SOLID_BREP", 1),
            ("ORIENTED_CLOSED_SHELL", 2),
            ("ORIENTED_OPEN_SHELL", 2),
            ("SHELL_BASED_SURFACE_MODEL", 1),
        ];
        let swept = [
            ("EXTRUDED_FACE_SOLID", 1),
            ("ORIENTED_FACE", 2),
            ("REVOLVED_FACE_SOLID", 1),
        ];
        let kinds: [(u64, Vec<(&str, usize)>); 9] = [
            // A vertex.
            (
                5,
                vec![
                    ("EDGE", 1),
                    ("EDGE", 2),
                    ("EDGE_CURVE", 1),
                    ("EDGE_CURVE", 2),
                    ("SUBEDGE", 1),
                    ("SUBEDGE", 2),
                    ("VERTEX_LOOP", 1),
                ],
            ),
            // An edge.
            (
                6,
                vec![
                    ("CONNECTED_EDGE_SET", 1),
                    ("EDGE_LOOP", 1),
                    ("OPEN_PATH", 1),
                    ("ORIENTED_EDGE", 3),
                    ("PATH", 1),
                    ("SEAM_EDGE", 3),
                    ("SUBEDGE", 3),
                ],
            ),
            // A loop.
            (
                7,
                vec![
                    ("FACE_BOUND", 1),
                    ("FACE_OUTER_BOUND", 1),
                    ("ORIENTED_PATH", 2),
                ],
            ),
            // A bound.
            (
                8,
                vec![("ADVANCED_FACE", 1), ("FACE", 1), ("FACE_SURFACE", 1)],
            ),
            // A face, a shell, a primitive, another solid, and a body of shells.
            (9, [faces, swept].concat()),
            (10, shells.to_vec()),
            (11, vec![("CSG_SOLID", 1), ("SOLID_REPLICA", 1)]),
            (12, vec![("SOLID_REPLICA", 1)]),
            (14, vec![]),
        ];
        let names = names();
        for (child, mut want) in kinds {
            let mut at = Vec::new();
            let mut entities = Vec::new();
            for &name in &names {
                for place in 0..14 {
                    let mut params = vec!["$".to_owned(); 14];
                    params[place] = format!("(#{child})");
                    at.push((name, place));
                    entities.push(format!("{name}({})", params.join(",")));
                }
            }
            let mut got: Vec<_> = at
                .into_iter()
                .zip(held(&entities))
                .filter(|(_, held)| !held.is_empty())
                .map(|(at, _)| at)
                .collect();
            got.sort_unstable();
            want.sort_unstable();
            assert_eq!(got, want, "#{child}");
        }
    }

    /// A turned type takes nothing by what it derives, in whichever record that stands: the
    /// declaring one, one between them or its own, each with its own attributes or with all.
    #[test]
    fn a_turned_type_holds_only_what_it_turns_in_every_encoding() {
        // What it turns, what it derives, and the records: those of the declaring type, of the
        // types between and of the turned one, `W` for the derived attributes.
        let shell = |kind: &str| {
            let turned = format!("ORIENTED_{kind}");
            [
                ["()", "(*)", "(W)", "('',W)"]
                    .map(|p| format!("CONNECTED_FACE_SET{p}"))
                    .to_vec(),
                ["()", "('',W)"].map(|p| format!("{kind}{p}")).to_vec(),
                ["(#10,.T.)", "('',W,#10,.T.)", "('',*,#10,W)"]
                    .map(|p| format!("{turned}{p}"))
                    .to_vec(),
            ]
        };
        let all = |sets: [&[&str]; 3]| sets.map(|s| s.iter().map(|&r| r.to_owned()).collect());
        let kinds: [(u64, &str, [Vec<String>; 3]); 5] = [
            (10, "(#9)", shell("OPEN_SHELL")),
            (10, "(#9)", shell("CLOSED_SHELL")),
            (
                9,
                "(#8)",
                all([
                    &["", "FACE()", "FACE(*)", "FACE(W)", "FACE('',W)"],
                    &[""],
                    &["ORIENTED_FACE(#9,.T.)", "ORIENTED_FACE('',W,#9,.T.)"],
                ]),
            ),
            (
                7,
                "(#6)",
                all([
                    &["", "PATH()", "PATH(*)", "PATH(W)", "PATH('',W)"],
                    &[""],
                    &["ORIENTED_PATH(#7,.T.)", "ORIENTED_PATH('',W,#7,.T.)"],
                ]),
            ),
            (
                6,
                "#5",
                all([
                    &["", "EDGE()", "EDGE(*,*)", "EDGE(W,W)", "EDGE('',W,W)"],
                    &["ORIENTED_EDGE(#6,.T.)", "ORIENTED_EDGE('',W,W,#6,.T.)"],
                    &["", "SEAM_EDGE($)", "SEAM_EDGE('',W,W,#6,.T.,$)"],
                ]),
            ),
        ];
        for (right, wrong, [declaring, between, own]) in kinds {
            let mut entities = Vec::new();
            for a in &declaring {
                for b in &between {
                    for c in &own {
                        let e = format!("({a} {b} {c} REPRESENTATION_ITEM(''))");
                        entities.push(e.replace('W', wrong));
                    }
                }
            }
            for (entity, mut got) in entities.iter().zip(held(&entities)) {
                got.dedup();
                assert_eq!(got, [right], "{entity}");
            }
        }
    }

    /// The reference in its right place and none in another, geometry and complex instances too.
    #[test]
    fn an_entity_holds_only_what_its_attributes_can() {
        for (entity, want) in [
            // Numbers alone.
            ("CARTESIAN_POINT('',(#9,#1,#2))", &[][..]),
            ("DIRECTION('',(#9,#1,#2))", &[]),
            // The control points alone, not a knot, a weight or a coordinate.
            (
                "B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#9,#2),.U.,.F.,.F.,(#1),(#1),.U.)",
                &[1],
            ),
            (
                "BEZIER_SURFACE('',1,1,((#1,#12),(#5,#1)),.U.,#1,.F.,.F.)",
                &[1, 1],
            ),
            (
                "(B_SPLINE_CURVE(#1,(#9,#1),.U.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((#1),(#1),.U.)
RATIONAL_B_SPLINE_CURVE((#1)))",
                &[1],
            ),
            (
                "(B_SPLINE_SURFACE(1,#1,((#1),(#9)),.U.,.F.,.F.,.F.)
RATIONAL_B_SPLINE_SURFACE(((#1))))",
                &[1],
            ),
            ("(RATIONAL_B_SPLINE_CURVE((#1)))", &[]),
            // Geometry: no topology and no solid.
            ("PLANE('',#12)", &[]),
            ("AXIS2_PLACEMENT_3D('',#12,#11,#9)", &[]),
            ("SURFACE_OF_REVOLUTION('',#6,#19)", &[19]),
            ("BLOCK('',#3,#9,#12,1.)", &[3]),
            ("BLOCK('',#12,#9,#3,1.)", &[]),
            ("EXTRUDED_AREA_SOLID('',#15,#2,1.)", &[15, 2]),
            ("EXTRUDED_AREA_SOLID('',#4,#12,1.)", &[]),
            ("REVOLVED_AREA_SOLID('',#15,#3,1.)", &[15]),
            ("SURFACE_CURVE('',#16,(#16,#4),.CURVE_3D.)", &[16, 4]),
            ("PCURVE('',#4,#17)", &[4]),
            ("PCURVE('',#4,#18)", &[4, 18]),
            ("DEFINITIONAL_REPRESENTATION('',(#16,#1,#9),#16)", &[16]),
            (
                "(DEFINITIONAL_REPRESENTATION() REPRESENTATION('',(#16),#16))",
                &[16],
            ),
            // An operator: directions as axes and a point as origin, after one to three labels.
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#2,$,#1,1.,#2)",
                &[2, 1, 2],
            ),
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#2,#2,#1,1.,$)",
                &[2, 2, 1],
            ),
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',#2,#2,#1,1.,$)",
                &[2, 2, 1],
            ),
            ("CARTESIAN_TRANSFORMATION_OPERATOR_3D(#1,$,$,#1,1.,$)", &[1]),
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#2,$,#1,#1,#1)",
                &[2, 1],
            ),
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#1,#1,#2,1.,$)",
                &[],
            ),
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM(#2,#1,#2,#1,#1,$,#1,#2)",
                &[2, 1],
            ),
            (
                "CARTESIAN_TRANSFORMATION_OPERATOR_2D(#1,#1,#2,$,#1,#1)",
                &[2, 1],
            ),
            (
                "(CARTESIAN_TRANSFORMATION_OPERATOR(#2,$,#1,#1) CARTESIAN_TRANSFORMATION_OPERATOR_3D(#2)
FUNCTIONALLY_DEFINED_TRANSFORMATION(#1,#1) REPRESENTATION_ITEM(#1))",
                &[2, 1, 2],
            ),
            // The one face or solid that a solid is made of, only in its place.
            ("EXTRUDED_FACE_SOLID('',#9,#2,1.)", &[9, 2]),
            ("REVOLVED_FACE_SOLID('',#4,#9,1.)", &[]),
            ("(EXTRUDED_FACE_SOLID(#10,1.) SWEPT_FACE_SOLID(#9))", &[9]),
            ("SOLID_REPLICA('',#12,#11)", &[12]),
            ("SOLID_REPLICA('',#9,#11)", &[]),
            ("(REPRESENTATION_ITEM(#9) SOLID_REPLICA(#9,#11))", &[]),
            ("(REPRESENTATION_ITEM(#9) SOLID_REPLICA(#12,#9))", &[12]),
            ("CSG_SOLID('',#11)", &[11]),
            ("CSG_SOLID('',#9)", &[]),
            ("(CSG_SOLID(#9) REPRESENTATION_ITEM(#9))", &[]),
            ("(CSG_SOLID(#11) REPRESENTATION_ITEM(#9))", &[11]),
            // Topology: what is below it, and its geometry.
            ("ADVANCED_FACE('',(#8),#9,.T.)", &[8]),
            ("ADVANCED_FACE('',(#8,#10),#12,.T.)", &[8]),
            ("ORIENTED_FACE('',*,#9,.T.)", &[9]),
            ("EDGE_CURVE('',#5,#5,#6,.T.)", &[5, 5]),
            ("ORIENTED_EDGE('',*,*,#6,.T.)", &[6]),
            ("ORIENTED_FACE('',*,#9,#9)", &[9]),
            ("ORIENTED_FACE('',(#8),$,.T.)", &[]),
            ("(FACE((#8)) ORIENTED_FACE(#9,#9))", &[9]),
            ("(ORIENTED_FACE('',*,#9,#9))", &[9]),
            ("(EDGE(#5,#5) ORIENTED_EDGE(#6,#6))", &[6]),
            (
                "(EDGE(#5,#6) EDGE_CURVE(#6,.T.) REPRESENTATION_ITEM(#5))",
                &[5],
            ),
            (
                "(FACE((#8,#9)) FACE_SURFACE(#4,#9) REPRESENTATION_ITEM(#9))",
                &[8, 4],
            ),
            ("CLOSED_SHELL('',(#9,#10))", &[9]),
            ("OPEN_SHELL(#9,(#9))", &[9]),
            (
                "(CONNECTED_FACE_SET((#9)) OPEN_SHELL(#9) REPRESENTATION_ITEM(#9))",
                &[9],
            ),
            ("ORIENTED_CLOSED_SHELL('',*,#10,.T.)", &[10]),
            // A body holds the shells it lists, but not what is mapped from elsewhere.
            ("SHELL_BASED_SURFACE_MODEL('',(#10,#13))", &[10]),
            ("SHELL_BASED_SURFACE_MODEL(#10,(#9,#10))", &[10]),
            ("MANIFOLD_SOLID_BREP(#10,#9)", &[]),
            (
                "(BREP_WITH_VOIDS((#10)) MANIFOLD_SOLID_BREP(#10) REPRESENTATION_ITEM(#10))",
                &[10, 10],
            ),
        ] {
            assert_eq!(held(&[entity.to_owned()])[0], want, "{entity}");
        }
    }
}
