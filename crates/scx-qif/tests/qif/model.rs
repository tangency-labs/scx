// Written for solidcorex. Apache-2.0.
//! A written part: its elements refer to each other as the schema's keys ask, its geometry
//! meets where its topology says, and its identifiers are the caller's.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_brep::{Brep, Document, Entity, Located, Locus, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_qif::{
    Body, Header, Identified, LengthUnit, LostIdentifier, NoElement, Part, QifError, Uuid, Written,
    write,
};
use scx_step::write::{BodyCause, Unwritable};
use scx_surface::Surface;

use crate::bodies::{self, V, all, block, run};
use crate::tree::{LENGTHS, Node, numbers, same_in_inches};

const DOCUMENT: &str = "0f0e5c2a-6f1b-4a57-9d0e-3b1c2d4e5f60";

pub fn document() -> Uuid {
    Uuid::new(DOCUMENT).unwrap()
}

/// The `k`-th identifier of a test.
pub fn uuid(k: usize) -> Uuid {
    Uuid::new(format!("a0000000-0000-4000-8000-{k:012x}")).unwrap()
}

pub fn certified(w: Written) -> String {
    let (text, p, _) = w.into_parts();
    assert!(p.is_certified(), "{p:?}");
    text
}

/// `text`, left in the folder `SCX_QIF_OUT` names, if it is set.
pub fn kept(name: &str, text: String) -> String {
    if let Some(dir) = std::env::var_os("SCX_QIF_OUT") {
        std::fs::write(
            std::path::Path::new(&dir).join(format!("{name}.qif")),
            &text,
        )
        .unwrap();
    }
    text
}

fn written(name: &str, body: &Brep) -> String {
    written_in(LengthUnit::Millimetre, name, name, body)
}

/// `body` with its lengths in `unit`, left as `file`.
fn written_in(unit: LengthUnit, file: &str, name: &str, body: &Brep) -> String {
    let part = Part::new(name, vec![Body::new(name, body)]);
    let header = Header::default().in_unit(unit);
    kept(
        file,
        certified(run(|cx| write(&document(), &header, &part, cx)).unwrap()),
    )
}

pub fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
fn near(a: V, b: V) -> bool {
    near_by(a, b, 1e-9)
}

pub fn near_by(a: V, b: V, by: f64) -> bool {
    norm(sub(a, b)) < by
}

/// The elements of a document by number.
pub struct Doc<'a> {
    pub by_id: BTreeMap<u32, &'a Node>,
}

impl<'a> Doc<'a> {
    pub fn new(root: &'a Node) -> Self {
        let mut by_id = BTreeMap::new();
        for n in root.all() {
            if n.given("id").is_some() {
                assert!(by_id.insert(n.id(), n).is_none(), "id {} twice", n.id());
            }
        }
        Self { by_id }
    }

    /// The element a reference such as `Surface` names.
    pub fn to(&self, reference: &Node) -> &'a Node {
        self.by_id[&reference.ids()[0]]
    }

    fn vertex(&self, reference: &Node) -> V {
        let v = self.to(reference);
        assert_eq!(v.name, "Vertex");
        self.to(v.at("Point")).at("XYZ").point()
    }

    /// Points along the `Edge` `e`, from its beginning to its end, on its curve.
    fn along(&self, e: &Node) -> Vec<V> {
        let c = &self.to(e.at("Curve")).children[0];
        let domain = numbers(c.given("domain").unwrap());
        assert!(domain[0] < domain[1], "{domain:?}");
        (0..=16)
            .map(|k| domain[0] + (domain[1] - domain[0]) * f64::from(k) / 16.0)
            .map(|t| curve_point(c, t))
            .collect()
    }

    /// Points round the `Loop` `l`, one edge after the other.
    fn round(&self, l: &Node) -> Vec<V> {
        let mut out: Vec<V> = Vec::new();
        for c in l.at("CoEdges").children.iter() {
            let oriented = c.at("EdgeOriented");
            let mut points = self.along(self.to(oriented));
            if oriented.given("turned") == Some("true") {
                points.reverse();
            }
            if let Some(last) = out.last() {
                assert!(near(*last, points[0]), "a loop has a gap");
            }
            out.extend(points);
        }
        assert!(near(out[0], *out.last().unwrap()), "a loop is open");
        out
    }
}

/// The point of a curve's core at `t`.
pub fn curve_point(c: &Node, t: f64) -> V {
    let conic = |a: f64, b: f64| {
        let (o, x, z) = (
            c.at("Center").point(),
            c.at("DirBeg").point(),
            c.at("Normal").point(),
        );
        let y = cross(z, x);
        let (sin, cos) = fmath::sin_cos(t);
        [0, 1, 2].map(|i| o[i] + a * cos * x[i] + b * sin * y[i])
    };
    match c.name.as_str() {
        "Segment13Core" => {
            let (a, b) = (c.at("StartPoint").point(), c.at("EndPoint").point());
            [0, 1, 2].map(|i| a[i] + t * (b[i] - a[i]))
        }
        "ArcCircular13Core" => conic(c.at("Radius").number(), c.at("Radius").number()),
        "ArcConic13Core" => conic(c.at("A").number(), c.at("B").number()),
        "Nurbs13Core" => {
            let points = c.at("CPs").numbers();
            let points: Vec<V> = points.chunks(3).map(|p| p.try_into().unwrap()).collect();
            let weights = c
                .find("Weights")
                .map_or_else(|| vec![1.0; points.len()], Node::numbers);
            de_boor(
                c.at("Order").number() as usize,
                &c.at("Knots").numbers(),
                &points,
                &weights,
                t,
            )
        }
        other => panic!("{other}"),
    }
}

/// A rational spline's point by de Boor's recurrence.
fn de_boor(order: usize, knots: &[f64], points: &[V], weights: &[f64], t: f64) -> V {
    assert_eq!(knots.len(), points.len() + order);
    let p = order - 1;
    let k = (p..points.len())
        .rev()
        .find(|k| knots[*k] <= t && knots[*k] < knots[*k + 1])
        .unwrap();
    let mut d: Vec<[f64; 4]> = (0..=p)
        .map(|j| {
            let (q, w) = (points[j + k - p], weights[j + k - p]);
            [q[0] * w, q[1] * w, q[2] * w, w]
        })
        .collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let a = (t - knots[i]) / (knots[i + p + 1 - r] - knots[i]);
            d[j] = [0, 1, 2, 3].map(|x| (1.0 - a) * d[j - 1][x] + a * d[j][x]);
        }
    }
    let q = d[p];
    [q[0] / q[3], q[1] / q[3], q[2] / q[3]]
}

/// How far `q` is from a surface's core, whether it is on the piece the core states, and the
/// core's own normal there.
fn on_surface(s: &Node, q: V) -> (f64, bool, V) {
    let eps = 1e-9;
    match s.name.as_str() {
        "Plane23Core" => {
            let (o, u, v) = (
                s.at("Origin").point(),
                s.at("DirU").point(),
                s.at("DirV").point(),
            );
            let n = cross(u, v);
            let d = sub(q, o);
            let inside = [("domainU", u), ("domainV", v)].iter().all(|(name, dir)| {
                let range = numbers(s.given(name).unwrap());
                let x = dot(d, *dir);
                range[0] - eps <= x && x <= range[1] + eps
            });
            (dot(d, n).abs(), inside, n)
        }
        "Cylinder23Core" | "Cone23Core" => {
            let (o, z) = (
                s.at("Axis/AxisPoint").point(),
                s.at("Axis/Direction").point(),
            );
            let length = s.at("Length").number();
            let [bottom, top] = if s.name == "Cone23Core" {
                ["DiameterBottom", "DiameterTop"].map(|d| s.at(d).number())
            } else {
                [s.at("Diameter").number(); 2]
            };
            assert!(bottom >= 0.0 && top >= 0.0 && length > 0.0);
            assert!(dot(z, s.at("Sweep/DirBeg").point()).abs() < 1e-12);
            assert_eq!(s.at("Sweep/DomainAngle").numbers(), [0.0, TAU]);
            let h = dot(sub(q, o), z);
            let out = sub(sub(q, o), z.map(|x| x * h));
            let slope = (top - bottom) / 2.0 / length;
            let off = (norm(out) - (bottom / 2.0 + slope * h)).abs();
            let outward = out.map(|x| x / norm(out).max(1e-300));
            let n = sub(outward, z.map(|x| x * slope));
            (off, -eps <= h && h <= length + eps, n)
        }
        "Sphere23Core" => {
            let d = sub(q, s.at("Location").point());
            let sweep = s.at("LatitudeLongitudeSweep");
            assert_eq!(
                sweep.at("DomainLatitude").numbers(),
                [-FRAC_PI_2, FRAC_PI_2]
            );
            ((norm(d) - s.at("Diameter").number() / 2.0).abs(), true, d)
        }
        "Torus23Core" => {
            let (o, z) = (
                s.at("Axis/AxisPoint").point(),
                s.at("Axis/Direction").point(),
            );
            let h = dot(sub(q, o), z);
            let out = sub(sub(q, o), z.map(|x| x * h));
            let ring = out.map(|x| x / norm(out) * s.at("DiameterMajor").number() / 2.0);
            let d = sub(sub(q, o), ring);
            let sweep = s.at("LatitudeLongitudeSweep");
            assert_eq!(sweep.at("DomainLatitude").numbers(), [-PI, PI]);
            (
                (norm(d) - s.at("DiameterMinor").number() / 2.0).abs(),
                true,
                d,
            )
        }
        other => panic!("{other}"),
    }
}

/// Every number is used once, `idMax` is the greatest, every count is right and every
/// reference finds an element of the kind it needs.
#[test]
fn every_reference_finds_its_element_and_every_count_is_right() {
    for (name, body, _) in all() {
        let root = Node::read(&written(name, &body));
        let doc = Doc::new(&root);
        assert_eq!(root.name, "QIFDocument");
        assert_eq!(root.given("versionQIF"), Some("3.0.0"));
        let max = doc.by_id.keys().last().unwrap().to_string();
        assert_eq!(root.given("idMax"), Some(max.as_str()), "{name}");
        for n in root.all() {
            if let Some(count) = n.given("n") {
                assert_eq!(count, n.children.len().to_string(), "{name}: {}", n.name);
                assert!(!n.children.is_empty());
            }
            let kinds: &[&str] = match n.name.as_str() {
                "Point" if !n.children.is_empty() && n.given("id").is_none() => &["Point"],
                "Curve" => &["Segment13", "ArcCircular13", "ArcConic13", "Nurbs13"],
                "VertexBeg" | "VertexEnd" | "VertexIds" => &["Vertex"],
                "EdgeOriented" | "EdgeIds" => &["Edge"],
                "Surface" => &[
                    "Plane23",
                    "Cylinder23",
                    "Cone23",
                    "Sphere23",
                    "Torus23",
                    "Nurbs23",
                ],
                "LoopIds" => &["Loop"],
                "FaceIds" => &["Face"],
                "ShellIds" => &["Shell"],
                "BodyIds" => &["Body"],
                "RootPart" => &["Part"],
                _ => continue,
            };
            for id in n.ids() {
                assert!(kinds.contains(&doc.by_id[&id].name.as_str()), "{name}");
            }
        }
    }
}

/// The topology is the body's own: the counts of a block, and of the others from the kernel.
#[test]
fn every_face_edge_and_vertex_of_a_body_is_written_once() {
    for (name, body, form) in all() {
        let root = Node::read(&written(name, &body));
        let count = |n: &str| {
            root.at("Product/TopologySet")
                .children
                .iter()
                .flat_map(|s| &s.children)
                .filter(|c| c.name == n)
                .count()
        };
        assert_eq!(count("Face"), body.faces().count(), "{name}");
        let curves = body
            .edges()
            .filter(|e| matches!(e.geometry().shape, scx_brep::EdgeShape::Curve { .. }))
            .count();
        assert_eq!(count("Edge"), curves, "{name}");
        assert_eq!(count("Body"), 1, "{name}");
        assert_eq!(root.named("Body")[0].given("form"), Some(form), "{name}");
        assert_eq!(root.named("Body")[0].given("label"), Some(name));
        if name == "block" {
            assert_eq!(
                [count("Face"), count("Edge"), count("Vertex"), count("Loop")],
                [6, 12, 8, 6]
            );
        }
    }
}

/// Each edge begins and ends at its vertices, each loop closes, and each loop lies on the
/// stated piece of its face's surface.
#[test]
fn curves_end_at_their_vertices_and_loops_close_on_their_surfaces() {
    let units = [LengthUnit::Millimetre, LengthUnit::Inch];
    for ((name, body, _), unit) in all()
        .into_iter()
        .flat_map(|b| units.map(|u| (b.clone(), u)))
    {
        let file = match unit {
            LengthUnit::Inch => format!("inch_{name}"),
            _ => name.to_owned(),
        };
        let root = Node::read(&written_in(unit, &file, name, &body));
        let doc = Doc::new(&root);
        for e in root.named("Edge") {
            let points = doc.along(e);
            assert!(near(points[0], doc.vertex(e.at("VertexBeg"))), "{name}");
            assert!(
                near(*points.last().unwrap(), doc.vertex(e.at("VertexEnd"))),
                "{name}"
            );
        }
        for f in root.named("Face") {
            let s = &doc.to(f.at("Surface")).children[0];
            for l in f.at("LoopIds").ids() {
                for q in doc.round(doc.by_id[&l]) {
                    if s.name == "Nurbs23Core" {
                        continue;
                    }
                    let (off, inside, _) = on_surface(s, q);
                    assert!(off < 1e-9, "{name} {}: {off}", s.name);
                    assert!(inside, "{name} {}: past its piece", s.name);
                }
            }
        }
    }
}

/// The normal out of the material, from the surface and `turned` alone, points out of the
/// convex bodies, and into the hole of the plate.
#[test]
fn turned_says_which_side_of_a_face_is_outside() {
    for (name, body, _) in all() {
        let root = Node::read(&written(name, &body));
        let doc = Doc::new(&root);
        let vertices: Vec<V> = root
            .named("VertexIds")
            .iter()
            .flat_map(|v| v.ids())
            .map(|v| doc.to(doc.by_id[&v].at("Point")).at("XYZ").point())
            .collect();
        for f in root.named("Face") {
            let s = &doc.to(f.at("Surface")).children[0];
            let turned = match f.given("turned") {
                Some("true") => -1.0,
                Some("false") => 1.0,
                other => panic!("{other:?}"),
            };
            let q = doc.round(doc.by_id[&f.at("LoopIds").ids()[0]])[5];
            match (name, s.name.as_str()) {
                ("patch", _) => continue,
                ("hollow", _) => {
                    // Out of the block, and into its cavity 3 to 7 about (5, 5, 5).
                    let (_, _, n) = on_surface(s, q);
                    let away = dot(n, sub(q, [5.0; 3])) * turned;
                    let inner = q.iter().all(|x| (2.9..7.1).contains(x));
                    assert!(if inner { away < 0.0 } else { away > 0.0 });
                }
                ("plate", "Cylinder23Core") if s.at("Diameter").number() == 8.0 => {
                    let (_, _, n) = on_surface(s, q);
                    let away = dot(n, sub(q, [20.0, 15.0, q[2]])) * turned;
                    assert!(away < 0.0, "the hole's normal points into the hole");
                }
                ("torus", _) => {
                    // The normal of a ring points away from its centre circle.
                    assert_eq!(turned, 1.0);
                }
                _ => {
                    let n = vertices.len() as f64;
                    let mut c = [0.0; 3];
                    for v in &vertices {
                        c = [0, 1, 2].map(|i| c[i] + v[i] / n);
                    }
                    let (_, _, normal) = on_surface(s, q);
                    assert!(dot(normal, sub(q, c)) * turned > 0.0, "{name} {}", s.name);
                }
            }
        }
    }
}

/// A plane's outer loop runs counter-clockwise about the plane's own normal and its holes run
/// clockwise, on turned faces too.
#[test]
fn loops_run_about_the_surface_normal_whatever_turned_says() {
    let mut seen = [0; 2];
    for (name, body, _) in all() {
        let root = Node::read(&written(name, &body));
        let doc = Doc::new(&root);
        for f in root.named("Face") {
            let s = &doc.to(f.at("Surface")).children[0];
            if s.name != "Plane23Core" {
                continue;
            }
            assert_eq!(f.given("hasOuter"), Some("true"));
            let o = s.at("Origin").point();
            let n = cross(s.at("DirU").point(), s.at("DirV").point());
            for (k, l) in f.at("LoopIds").ids().iter().enumerate() {
                let l = doc.by_id[l];
                let points = doc.round(l);
                let area: f64 = points
                    .windows(2)
                    .map(|w| dot(cross(sub(w[0], o), sub(w[1], o)), n))
                    .sum();
                let form = l.given("form").unwrap();
                assert_eq!(form, if k == 0 { "OUTER" } else { "INNER" });
                assert_eq!(area > 0.0, k == 0, "{name}");
                seen[k.min(1)] += 1;
            }
        }
    }
    // The plate's top and bottom have the hole.
    assert_eq!(seen[1], 2);
    assert!(seen[0] > 20);
}

/// The control points run along u fastest: the net's four corners are the patch's corners in
/// that order, and the rows of constant u or v that bound it are its four edges.
#[test]
fn a_spline_patch_states_its_net_along_u_fastest() {
    let root = Node::read(&written("patch", &bodies::patch()));
    let s = root.named("Nurbs23Core")[0];
    assert_eq!(
        [s.at("OrderU").number(), s.at("OrderV").number()],
        [3.0, 2.0]
    );
    assert_eq!(s.at("KnotsU").numbers(), [0.0, 0.0, 0.0, 2.0, 2.0, 2.0]);
    assert_eq!(s.at("KnotsV").numbers(), [0.0, 0.0, 1.0, 1.0]);
    assert_eq!(s.at("CPs").given("count"), Some("6"));
    assert_eq!(
        s.at("CPs").numbers(),
        [
            0.0, 0.0, 0.0, 5.0, 0.0, 4.0, 10.0, 0.0, 0.0, // v = 0
            0.0, 10.0, 1.0, 5.0, 10.0, 6.0, 10.0, 12.0, 0.0, // v = 1
        ]
    );
    assert_eq!(s.at("Weights").numbers(), [1.0, 2.0, 1.0, 1.0, 2.0, 1.0]);
}

/// The solid with a cavity has an outer shell first and an inner one, both closed.
#[test]
fn a_cavity_is_an_inner_shell() {
    let root = Node::read(&written("hollow", &bodies::hollow()));
    let shells = root.named("Shell");
    let forms: Vec<_> = shells.iter().map(|s| s.given("form").unwrap()).collect();
    assert_eq!(forms, ["OUTER", "INNER"]);
    assert!(shells.iter().all(|s| s.given("closed") == Some("true")));
    assert_eq!(
        root.at("Product/TopologySet/BodySet/Body/ShellIds")
            .ids()
            .len(),
        2
    );
    let sheet = Node::read(&written("patch", &bodies::patch()));
    assert_eq!(sheet.named("Shell")[0].given("closed"), Some("false"));
}

/// Every element that can hold one has the identifier its entity was given, letter for letter,
/// under the number the writer reports for it.
#[test]
fn the_callers_identifiers_stand_on_the_document_the_part_and_the_entities() {
    let body = bodies::plate();
    let mut entities: Vec<Entity> = Vec::new();
    entities.extend(body.faces().map(|f| Entity::Face(f.id())));
    entities.extend(body.edges().map(|e| Entity::Edge(e.id())));
    entities.extend(body.vertices().map(|v| Entity::Vertex(v.id())));
    let solid = body.regions().find(|r| r.is_solid()).unwrap();
    entities.push(Entity::Region(solid.id()));
    entities.push(Entity::Shell(solid.shells().next().unwrap().id()));
    let named: Vec<Identified> = entities
        .iter()
        .enumerate()
        .map(|(k, e)| Identified {
            entity: *e,
            uuid: uuid(k),
        })
        .collect();
    let upper = "C0FFEE00-0000-4000-8000-00000000000A";
    let part = Part::new("Plate", vec![Body::new("Plate", &body).identified(&named)])
        .identified(Uuid::new(upper).unwrap())
        .numbered("P-100", "B");
    let header = Header::new("tests")
        .by("A. Author", "An organization")
        .describing("A plate with a hole")
        .at("2026-12-24T20:54:44Z");
    let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
    assert!(w.left_out().is_empty());
    let numbers = w.entities.clone();
    let root = Node::read(&kept("identified", certified(w)));
    let doc = Doc::new(&root);
    assert_eq!(root.at("QPId").text, DOCUMENT);
    let p = root.at("Product/PartSet/Part");
    assert_eq!(p.at("UUID").text, upper);
    assert_eq!(p.at("Header/Name").text, "Plate");
    assert_eq!(p.at("ModelNumber").text, "P-100");
    assert_eq!(p.at("Version").text, "B");
    assert_eq!(root.at("Version/TimeCreated").text, "2026-12-24T20:54:44Z");
    assert_eq!(root.at("Header/Application/Name").text, "tests");
    assert_eq!(root.at("Header/Author/Name").text, "A. Author");
    assert_eq!(root.at("Header/Description").text, "A plate with a hole");

    assert_eq!(numbers.len(), named.len());
    for (k, e) in entities.iter().enumerate() {
        let at = numbers.iter().find(|n| n.entity == *e).unwrap();
        let element = doc.by_id[&at.id];
        let kind = match e {
            Entity::Region(_) => "Body",
            Entity::Shell(_) => "Shell",
            Entity::Face(_) => "Face",
            Entity::Edge(_) => "Edge",
            Entity::Vertex(_) => "Vertex",
        };
        assert_eq!(element.name, kind);
        let a = element.at("Attributes/AttributeQPId");
        assert_eq!(a.given("name"), Some("PersistentId"));
        assert_eq!(a.at("Value").text, uuid(k).as_str());
    }
}

/// Without identifiers the document has none but its own.
#[test]
fn an_entity_without_an_identifier_gets_none() {
    let text = written("block", &block([1.0, 2.0, 3.0], [10.0, 20.0, 30.0]));
    let root = Node::read(&text);
    assert!(root.named("AttributeQPId").is_empty());
    assert!(root.named("UUID").is_empty());
    assert_eq!(root.named("QPId").len(), 1);
}

/// A pole is a vertex of the body but no edge of the document: its identifier is reported.
#[test]
fn an_identifier_with_no_element_is_reported() {
    let body = bodies::ball(&bodies::tilted(), 2.0);
    let pole = body
        .edges()
        .find(|e| matches!(e.geometry().shape, scx_brep::EdgeShape::Collapsed))
        .unwrap()
        .id();
    let named = [Identified {
        entity: Entity::Edge(pole),
        uuid: uuid(1),
    }];
    let part = Part::new("Ball", vec![Body::new("Ball", &body).identified(&named)]);
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    let lost = LostIdentifier {
        body: 0,
        entity: Entity::Edge(pole),
        why: NoElement::Collapsed,
    };
    assert_eq!(w.left_out().identifiers, [lost]);
    let e = w.refusing_left_out().unwrap_err();
    assert!(matches!(&e, QifError::LeftOut(l) if l.identifiers == [lost]));
    assert_eq!((e.name(), e.kind()), ("qif_left_out", ErrorKind::Refused));
    assert_eq!(e.loci(), vec![Locus::Entity(Entity::Edge(pole))]);
}

/// Several bodies are one part, each entity with the index of its body.
#[test]
fn bodies_of_one_part_share_the_numbering() {
    let (a, b) = (block([0.0; 3], [1.0; 3]), bodies::patch());
    let part = Part::new("Two", vec![Body::new("a", &a), Body::new("b", &b)]);
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    let count = |k: usize| {
        w.entities
            .iter()
            .filter(|e| e.body == k && matches!(e.entity, Entity::Face(_)))
            .count()
    };
    assert_eq!([count(0), count(1)], [6, 1]);
    let root = Node::read(&kept("two", certified(w)));
    let labels: Vec<_> = root
        .named("Body")
        .iter()
        .map(|b| b.given("label"))
        .collect();
    assert_eq!(labels, [Some("a"), Some("b")]);
    let part = root.at("Product/PartSet/Part/BodyIds").ids();
    let bodies: Vec<u32> = root.named("Body").iter().map(|b| b.id()).collect();
    assert_eq!(part, bodies);
}

/// Lengths are mm and angles radians, each stated against its SI unit.
/// A document in inches says what the one in mm says: every length over 25.4, and everything
/// else, the topology with its numbers too, to the letter.
#[test]
fn a_part_in_inches_has_every_length_in_inches_and_all_else_as_in_mm() {
    let mut seen = BTreeSet::new();
    for (name, body, _) in all() {
        let mm = Node::read(&written(name, &body));
        let inch = written_in(LengthUnit::Inch, &format!("inch_{name}"), name, &body);
        let inch = Node::read(&inch);
        let unit = inch.at("FileUnits/PrimaryUnits/LinearUnit");
        assert_eq!(unit.at("SIUnitName").text, "meter");
        assert_eq!(unit.at("UnitName").text, "inch");
        assert_eq!(unit.at("UnitConversion/Factor").text, "0.0254");
        same_in_inches(&mm, &inch, &mut seen);
    }
    let missing: Vec<_> = LENGTHS.iter().filter(|n| !seen.contains(**n)).collect();
    assert_eq!(missing, [&"tolerance"]);
}

#[test]
fn the_units_are_stated() {
    let root = Node::read(&written("units", &block([0.0; 3], [1.0; 3])));
    let units = root.at("FileUnits/PrimaryUnits");
    assert_eq!(units.at("LinearUnit/SIUnitName").text, "meter");
    assert_eq!(units.at("LinearUnit/UnitName").text, "mm");
    assert_eq!(units.at("LinearUnit/UnitConversion/Factor").text, "0.001");
    assert_eq!(units.at("AngularUnit/SIUnitName").text, "radian");
    assert!(units.find("AngularUnit/UnitConversion").is_none());
}

#[test]
fn the_same_part_gives_the_same_bytes() {
    let body = bodies::plate();
    assert_eq!(written("plate", &body), written("plate", &body));
}

/// Coordinates come back as the same bits, however small or large.
#[test]
fn numbers_read_back_as_they_were() {
    let lo = [0.1 + 0.2, -1.0 / 3.0, 1.5e-7];
    let body = block(lo, [1.0, 1.0, 1e4]);
    let root = Node::read(&written("numbers", &body));
    let mut read: Vec<[u64; 3]> = root
        .named("XYZ")
        .iter()
        .map(|p| p.point().map(|x| (x + 0.0).to_bits()))
        .collect();
    let mut own: Vec<[u64; 3]> = body
        .vertices()
        .map(|v| v.point())
        .map(|p| [p.x, p.y, p.z].map(|x| (x + 0.0).to_bits()))
        .collect();
    read.sort_unstable();
    own.sort_unstable();
    assert_eq!(read, own);
    let used: BTreeSet<_> = read.iter().map(|p| p[2]).collect();
    assert!(used.contains(&1.5e-7f64.to_bits()));
}

#[test]
fn what_cannot_be_written_is_refused_by_name() {
    let body = block([0.0; 3], [1.0; 3]);
    let other = bodies::plate();
    let of = |part: &Part<'_>, header: &Header| {
        run(|cx| write(&document(), header, part, cx)).unwrap_err()
    };
    let plain = Header::default();
    let e = of(&Part::new("none", Vec::new()), &plain);
    assert_eq!(e, QifError::Nothing);
    assert_eq!((e.name(), e.kind()), ("qif_nothing", ErrorKind::Refused));

    for bad in ["", "0f0e5c2a", "0f0e5c2a-6f1b-4a57-9d0e-3b1c2d4e5f6g"] {
        assert_eq!(Uuid::new(bad), Err(QifError::Uuid(bad.to_owned())));
    }
    let part = Part::new("one", vec![Body::new("one", &body)]);
    let e = of(&part, &Header::default().at("yesterday"));
    assert_eq!(e, QifError::Time("yesterday".to_owned()));
    let e = of(&part, &Header::new("a\u{0}b"));
    assert_eq!(e.name(), "qif_text");

    let face = other
        .faces()
        .map(|f| f.id())
        .find(|f| body.face(*f).is_none())
        .unwrap();
    let named = [Identified {
        entity: Entity::Face(face),
        uuid: uuid(1),
    }];
    let part = Part::new("one", vec![Body::new("one", &body).identified(&named)]);
    assert_eq!(
        of(&part, &plain),
        QifError::NoSuchEntity {
            body: 0,
            at: Entity::Face(face)
        }
    );
    let at = Entity::Face(body.faces().next().unwrap().id());
    let named = [uuid(1), uuid(2)].map(|uuid| Identified { entity: at, uuid });
    let part = Part::new("one", vec![Body::new("one", &body).identified(&named)]);
    let e = of(&part, &plain);
    assert_eq!(e, QifError::TwoIdentifiers { body: 0, at });
    assert_eq!(e.name(), "qif_two_identifiers");
}

/// A plane, cylinder or cone reaches without end where a face's loops are holes alone, and QIF
/// has only bounded ones: such a face is refused by name, not cut to the size of its hole. The
/// same boundary run the other way bounds a face that is written.
#[test]
fn a_face_with_no_outer_bound_on_an_endless_surface_is_refused() {
    let half = |body: &Brep| bodies::cut(body, &block([-9.0, -9.0, -1.0], [18.0, 9.0, 12.0]));
    let up = bodies::frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let can = half(&bodies::cylinder(&up, 4.0, 10.0));
    let horn = half(&bodies::cone(&up, [4.0, 2.0], 10.0));
    let cube = block([0.0; 3], [10.0; 3]);
    let wall = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
    let side = |b: &Brep, outside: bool| {
        let any = !b.faces().any(|f| wall(f.surface()));
        bodies::alone(b, |f| any || wall(f.surface()), outside)
    };
    for (body, element) in [(&cube, "Plane23"), (&can, "Cylinder23"), (&horn, "Cone23")] {
        let piece = side(body, false);
        let root = Node::read(&written(&format!("piece_{element}"), &piece));
        assert_eq!(root.named(element).len(), 1);

        let rest = side(body, true);
        let face = rest.faces().next().unwrap();
        assert_eq!(face.record().is_bounded_region(), Some(false), "{element}");
        let part = Part::new("rest", vec![Body::new("rest", &rest)]);
        let e = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap_err();
        let cause = BodyCause::Unwritable {
            at: Entity::Face(face.id()),
            what: Unwritable::Surface,
        };
        assert_eq!(e, QifError::Body { body: 0, cause }, "{element}");
    }
}

/// A closed surface without material is one shell of the document, the lining of the hollow it
/// encloses, and has that shell's identifier. The shell on its other side has no element.
#[test]
fn a_closed_surface_has_its_shells_identifier() {
    let skin = bodies::emptied(&block([0.0; 3], [10.0, 20.0, 30.0]));
    let shell = |outside: bool| {
        let r = skin.regions().find(|r| r.is_outside() == outside).unwrap();
        Entity::Shell(r.shells().next().unwrap().id())
    };
    let named = [(shell(false), uuid(1)), (shell(true), uuid(2))];
    let named = named.map(|(entity, uuid)| Identified { entity, uuid });
    let part = Part::new("Skin", vec![Body::new("Skin", &skin).identified(&named)]);
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    let lost = LostIdentifier {
        body: 0,
        entity: shell(true),
        why: NoElement::OtherShell,
    };
    assert_eq!(w.left_out().identifiers, [lost]);
    let at = w.entities.iter().find(|n| n.entity == shell(false));
    let id = at.unwrap().id;
    let root = Node::read(&kept("skin", certified(w)));
    let doc = Doc::new(&root);
    assert_eq!(root.named("Shell").len(), 1);
    let element = doc.by_id[&id];
    assert_eq!(element.name, "Shell");
    assert_eq!(element.given("closed"), Some("true"));
    let given = element.at("Attributes/AttributeQPId");
    assert_eq!(given.at("Value").text, uuid(1).as_str());
}

/// An error is one line whatever text it was given, and still holds that text as it was.
#[test]
fn an_error_prints_a_refused_text_on_one_line() {
    let bad = "0f0e5c2a\r\n\u{1b}[2K\u{2028}6f1b";
    let body = block([0.0; 3], [1.0; 3]);
    let part = Part::new("one", vec![Body::new("one", &body)]);
    let header = Header::default().at(bad);
    let time = run(|cx| write(&document(), &header, &part, cx)).unwrap_err();
    let uuid = Uuid::new(bad).unwrap_err();
    assert_eq!(time, QifError::Time(bad.to_owned()));
    assert_eq!(uuid, QifError::Uuid(bad.to_owned()));
    for e in [time, uuid] {
        for text in [e.to_string(), e.one_line().to_string()] {
            assert!(
                text.contains(r"`0f0e5c2a\r\n\u{1b}[2K\u{2028}6f1b`"),
                "{text}"
            );
        }
    }
}

/// An error about an entity leads to it.
#[test]
fn an_error_about_an_entity_has_its_place() {
    let at = Entity::Edge(block([0.0; 3], [1.0; 3]).edges().next().unwrap().id());
    let place = vec![Locus::Entity(at)];
    assert_eq!(QifError::NoSuchEntity { body: 0, at }.loci(), place);
    assert_eq!(QifError::TwoIdentifiers { body: 0, at }.loci(), place);
}

/// Two identifiers that differ only in case are one, and keep their letters.
#[test]
fn the_case_of_an_identifier_says_nothing() {
    let (a, b) = (document(), Uuid::new(DOCUMENT.to_uppercase()).unwrap());
    assert_eq!(a, b);
    assert_eq!(a.cmp(&b), std::cmp::Ordering::Equal);
    assert_ne!(a.as_str(), b.as_str());
}

/// A stated accuracy is never smaller than the entity is off. A line is written from vertex to
/// vertex, so what its own end misses its vertex by counts; a sampled record that found no
/// figure states none, not 0.
#[test]
fn an_accuracy_is_not_understated() {
    let zone = Document::default().resolution().zone().mm();
    let body = block([0.0; 3], [10.0; 3]);
    let at = |q: V| {
        let q = Point3::new(q[0], q[1], q[2]);
        let near = |v: &scx_brep::Vertex<'_>| (v.point() - q).length() < 1e-9;
        body.vertices().find(near).unwrap().id()
    };
    let (moved, plain) = (at([10.0; 3]), at([0.0; 3]));
    let recorded = bodies::edge_at(&body, [5.0, 10.0, 10.0]);
    let sampled = bodies::edge_at(&body, [5.0, 0.0, 0.0]);
    let record = |mm: f64, basis: Basis| {
        let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
        Some(Arc::new(Recorded { acc, basis }))
    };
    let owed = Basis::Sampled {
        owed: Owed::PinRetry,
    };
    let mut draft = body.edit();
    let v = draft.vertex_mut(moved).unwrap();
    v.point = Point3::new(10.01, 10.0, 10.0);
    v.accuracy = record(0.02, Basis::Measured);
    draft.edge_mut(recorded).unwrap().accuracy = record(1e-3, Basis::Measured);
    draft.edge_mut(sampled).unwrap().accuracy = record(0.0, owed);
    draft.vertex_mut(plain).unwrap().accuracy = record(0.0, owed);
    let body = draft.finish(&Document::default()).unwrap().0;

    let part = Part::new("off", vec![Body::new("off", &body)]);
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    let ids = w.entities.clone();
    let (text, provenance, _) = w.into_parts();
    assert!(!provenance.is_certified());
    let root = Node::read(&kept("off", text));
    let doc = Doc::new(&root);
    let stated = |e: Entity| {
        let id = ids.iter().find(|i| i.entity == e).unwrap().id;
        let t = doc.by_id[&id].given("tolerance");
        t.map(|t| t.parse::<f64>().unwrap())
    };
    let near = |x: Option<f64>, y: f64| {
        let x = x.unwrap();
        assert!(x >= y - 1e-14 && x < y + 1e-12, "{x} {y}");
    };
    near(stated(Entity::Vertex(moved)), 0.02);
    near(stated(Entity::Edge(recorded)), 0.011);
    let mut others = 0;
    for e in body.edges() {
        if e.id() != recorded && [e.start().id(), e.end().id()].contains(&moved) {
            near(stated(Entity::Edge(e.id())), 0.01 + zone);
            others += 1;
        }
    }
    assert_eq!(others, 2);
    assert_eq!(stated(Entity::Edge(sampled)), None);
    assert_eq!(stated(Entity::Vertex(plain)), None);
}

/// The decimal `t` times 10^27, exactly but for digits past that.
fn exact(t: &str) -> i128 {
    let (digits, power) = t
        .split_once('e')
        .map_or((t, 0), |(d, e)| (d, e.parse().unwrap()));
    let (whole, part) = digits.split_once('.').unwrap_or((digits, ""));
    let n: i128 = format!("{whole}{part}").parse().unwrap();
    let up = 27 + power - part.len() as i32;
    let by = 10_i128.pow(up.unsigned_abs());
    if up < 0 { n / by } else { n * by }
}

/// Every edge along x or z of a block, against its two planes: as far as the document's own
/// numbers put them apart, as doubles and as the decimals they are, its tolerance says so. Each
/// number is rounded alone, so far from the origin a document in inches moves them apart
/// (t2, 1298Q: the first two rows, where the recorded figures alone are too small).
#[test]
fn an_accuracy_holds_between_the_written_numbers() {
    let far = |k: i32| fmath::powi(2.0, k);
    let mut rows = vec![(far(30), 12e-6), (far(34), 25e-6)];
    for k in [0, 10, 20, 26, 29, 31, 33] {
        rows.extend([1.0, 1.37, 1.91].map(|m| (m * far(k), 11e-6)));
    }
    for (h, d) in rows {
        let body = block([0.0, h, 0.0], [10.0; 3]);
        let edge = bodies::edge_at(&body, [5.0, h + 10.0, 10.0]);
        let corner = |v: &scx_brep::Vertex<'_>| {
            let p = v.point();
            p.x > 5.0 && p.y > h + 5.0 && p.z > 5.0
        };
        let corner = body.vertices().find(corner).unwrap();
        let mut draft = body.edit();
        let record = |mm: f64| {
            let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
            let basis = Basis::Measured;
            Some(Arc::new(Recorded { acc, basis }))
        };
        for e in body.edges() {
            draft.edge_mut(e.id()).unwrap().accuracy = record(1e-10);
        }
        let v = draft.vertex_mut(corner.id()).unwrap();
        let p = corner.point();
        v.point = Point3::new(p.x, p.y + d, p.z);
        // As far as it really went, at the spacing of the numbers there.
        let d = v.point.y - p.y;
        v.accuracy = record(0.02);
        let body = draft.finish(&Document::default()).unwrap().0;
        for unit in [LengthUnit::Inch, LengthUnit::Millimetre] {
            let part = Part::new("far", vec![Body::new("far", &body)]);
            let header = Header::default().in_unit(unit);
            let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
            let moved = w.entities.iter().find(|i| i.entity == Entity::Edge(edge));
            let moved = moved.unwrap().id;
            let root = Node::read(&w.into_parts().0);
            let doc = Doc::new(&root);
            let mut looked = 0;
            for face in root.named("Face") {
                let plane = doc.to(face.at("Surface")).at("Plane23Core");
                let n = cross(plane.at("DirU").point(), plane.at("DirV").point());
                let axis = (0..3).find(|i| n[*i].abs() == 1.0).unwrap();
                let one = |n: &Node| {
                    let t = n.text.split(' ').nth(axis).unwrap().to_owned();
                    (t.parse::<f64>().unwrap(), exact(&t))
                };
                let plane = one(plane.at("Origin"));
                let l = doc.by_id[&face.at("LoopIds").ids()[0]];
                for c in &l.at("CoEdges").children {
                    let e = doc.to(c.at("EdgeOriented"));
                    let core = &doc.to(e.at("Curve")).children[0];
                    let t = e.given("tolerance").unwrap();
                    for end in ["StartPoint", "EndPoint"].map(|p| one(core.at(p))) {
                        let off = (end.0 - plane.0).abs();
                        assert!(off <= t.parse().unwrap(), "{h} {d} {unit:?}: {off} {t}");
                        let off = (end.1 - plane.1).abs();
                        assert!(off <= exact(t), "{h} {d} {unit:?}: {off} {t}");
                        looked += 1;
                    }
                    // Not overstated either: a few roundings at the size of the numbers.
                    let mm = match unit {
                        LengthUnit::Inch => t.parse::<f64>().unwrap() * 25.4,
                        _ => t.parse().unwrap(),
                    };
                    let most = 1e-10 + d + 16.0 * f64::EPSILON * (h + 30.0);
                    assert!(mm <= most, "{h} {d} {unit:?}: {mm} {most}");
                    assert!(e.id() != moved || mm >= d, "{mm} {d}");
                }
            }
            assert_eq!(looked, 48);
        }
    }
}

/// The same between a rim and its wall and flat, a rim's end and its vertex: a cylinder about z
/// far along y, whose rim begins on the x axis of its frame.
#[test]
fn a_rims_accuracy_holds_between_the_written_numbers() {
    for k in [0, 10, 20, 27, 30, 32, 34] {
        for m in [1.0, 1.37, 1.91] {
            let h = m * fmath::powi(2.0, k);
            let f = bodies::frame([0.3, h, 0.7], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
            let body = bodies::cylinder(&f, 3.0, 5.0);
            let mut draft = body.edit();
            let record = || {
                let acc = Accuracy::new(Length::from_mm(1e-10)).unwrap();
                let basis = Basis::Measured;
                Some(Arc::new(Recorded { acc, basis }))
            };
            for e in body.edges() {
                draft.edge_mut(e.id()).unwrap().accuracy = record();
            }
            for v in body.vertices() {
                draft.vertex_mut(v.id()).unwrap().accuracy = record();
            }
            let body = draft.finish(&Document::default()).unwrap().0;
            let part = Part::new("rim", vec![Body::new("rim", &body)]);
            for unit in [LengthUnit::Inch, LengthUnit::Millimetre] {
                let header = Header::default().in_unit(unit);
                let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
                let root = Node::read(&w.into_parts().0);
                let doc = Doc::new(&root);
                let wall = root.named("Cylinder23Core")[0];
                let radius = exact(&wall.at("Diameter").text) / 2;
                let y = |n: &Node| exact(n.text.split(' ').nth(1).unwrap());
                let mut rims = 0;
                for e in root.named("Edge") {
                    let core = &doc.to(e.at("Curve")).children[0];
                    if core.name != "ArcCircular13Core" {
                        continue;
                    }
                    rims += 1;
                    let says = |n: &Node| exact(n.given("tolerance").unwrap());
                    let begins = y(core.at("Center")) + exact(&core.at("Radius").text);
                    let of_wall = y(wall.at("Axis/AxisPoint")) + radius;
                    assert!((begins - of_wall).abs() <= says(e), "{h}: the wall");
                    let v = doc.to(e.at("VertexBeg"));
                    let at = y(doc.to(v.at("Point")).at("XYZ"));
                    assert!((begins - at).abs() <= says(v), "{h}: the vertex");
                }
                assert_eq!(rims, 2);
            }
        }
    }
}

/// The digits after the point of numbers from 1 up to 2, as whole numbers on one scale.
fn past_one<const N: usize>(texts: [&str; N]) -> [i128; N] {
    let parts = texts.map(|t| t.split_once('.').map_or(("1", ""), |p| (p.0, p.1)));
    let n = parts.iter().map(|p| p.1.len()).max().unwrap();
    parts.map(|(whole, part)| {
        assert_eq!(whole, "1");
        format!("{part:0<n$}0").parse().unwrap()
    })
}

/// A weight so small, 2^-1060, that a coordinate below 3e-5 times it is 0.
fn tiny() -> f64 {
    f64::from_bits(1 << 14)
}

/// A trimmed spline ends where its vertex is by the decimals of the document, not only by the
/// `f64`s they read back as: the knots 1 and 1 + 2^-k, the trim half way (t2, 1300C). Written as
/// the shortest decimals, each rounded alone, it ended 3e-5 mm off for k = 35.
#[test]
fn a_trimmed_spline_ends_at_its_vertex_in_decimals() {
    for k in [35, 40, 41] {
        trimmed_ends_at_its_vertex(k, 0.0, None);
    }
}

/// The control points given are not the ones the kernel evaluates: at this weight both
/// numerators of z are 0, so its curve is at 0 and they are 2e-5 mm above (t2, 1301F). The
/// evaluated ones are written, and the edge states no more than its own record and roundings.
#[test]
fn a_spline_of_little_weight_ends_at_its_vertex_in_decimals() {
    trimmed_ends_at_its_vertex(35, 2e-5, Some(vec![tiny(); 2]));
}

/// Writes a block with one edge a spline on the knots 1 and 1 + 2^-k, trimmed half way, its
/// control points at the height `z`, and compares its end with its vertex.
fn trimmed_ends_at_its_vertex(k: i32, z: f64, weights: Option<Vec<f64>>) {
    let (b, t) = (1.0 + fmath::powi(2.0, -k), 1.0 + fmath::powi(2.0, -k - 1));
    let knots = || KnotVector::new(1, vec![1.0, 1.0, b, b]).unwrap();
    let interval = Extent1d::new(1.0, t).unwrap();
    // On from `p` through `q`, as far again.
    let twice = |p: f64, q: f64| p + 2.0 * (q - p);
    let body = block([0.0; 3], [5.0; 3]);
    let id = bodies::edge_at(&body, [2.5, 0.0, 0.0]);
    let edge = body.edges().find(|e| e.id() == id).unwrap();
    let ends = [edge.start(), edge.end()].map(|v| {
        let p = v.point();
        [p.x, p.y, p.z]
    });
    let far = [0, 1, 2].map(|i| twice(ends[0][i], ends[1][i]));
    let net = [ends[0], far].map(|[x, y, _]| [x, y, z]).to_vec();
    let spline = NurbsCurve::new(knots(), net, weights).unwrap();
    let mut draft = body.edit();
    draft
        .attach_curve(id, Curve::Nurbs(Arc::new(spline)), interval)
        .unwrap();
    for f in body.faces() {
        for u in &mut draft.face_mut(f.id()).unwrap().loops[0].uses {
            if u.edge != id {
                continue;
            }
            let UseGeom::Pcurve { curve, interval: i } = &u.geom else {
                panic!("no pcurve")
            };
            let [p, q] = [i.min(), i.max()].map(|t| curve.point(t));
            let net = vec![[p.x, p.y], [twice(p.x, q.x), twice(p.y, q.y)]];
            let curve = NurbsCurve::new(knots(), net, None).unwrap();
            let curve = Curve2::Nurbs(Arc::new(curve));
            u.geom = UseGeom::Pcurve { curve, interval };
        }
    }
    let accuracy = Accuracy::new(Length::from_mm(1e-10)).unwrap();
    draft.edge_mut(id).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: accuracy,
        basis: Basis::Measured,
    }));
    let body = draft.finish(&Document::default()).unwrap().0;
    for unit in [LengthUnit::Millimetre, LengthUnit::Inch] {
        let part = Part::new("trim", vec![Body::new("trim", &body)]);
        let header = Header::default().in_unit(unit);
        let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
        let text = kept(&format!("trim-{k}-{z}-{unit:?}"), w.into_parts().0);
        let root = Node::read(&text);
        let doc = Doc::new(&root);
        let core = root.named("Nurbs13Core")[0];
        let all = &core.at("Knots").text;
        let all: Vec<&str> = all.split(' ').collect();
        let trim: Vec<&str> = core.given("domain").unwrap().split(' ').collect();
        let [k0, k1, k2, k3, t0, t1] = past_one([all[0], all[1], all[2], all[3], trim[0], trim[1]]);
        assert_eq!([k0, k1, t0], [0; 3]);
        assert_eq!(k2, k3);
        let edge = root.named("Edge").into_iter();
        let mut edge = edge.filter(|e| doc.to(e.at("Curve")).name == "Nurbs13");
        let edge = edge.next().unwrap();
        let says: f64 = edge.given("tolerance").unwrap().parse().unwrap();
        assert!(says < 1.1e-10, "{k} {unit:?}: {says} stated");
        let net = core.at("CPs").numbers();
        let vertex = doc.vertex(edge.at("VertexEnd"));
        for i in 0..3 {
            // `t1 / k2` of the way: half, and what the decimals miss that by.
            let way = net[3 + i] - net[i];
            let missed = way * ((2 * t1 - k2) as f64 / (2 * k2) as f64);
            let off = (net[i] + way / 2.0 - vertex[i] + missed).abs();
            assert!(
                off <= says,
                "{k} {unit:?}: {off} mm or inches, {says} stated"
            );
        }
    }
}

/// The same of a surface: the kernel's is flat at 0, with its edges, and its control points are
/// 2e-5 mm above.
#[test]
fn a_surface_of_little_weight_is_as_near_its_edges_as_they_say() {
    let ku = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = [[0.0, 0.0], [0.0, 10.0], [10.0, 0.0], [10.0, 10.0]].map(|[x, y]| [x, y, 2e-5]);
    let net = Net::new(2, 2, net.to_vec()).unwrap();
    let weights = Net::new(2, 2, vec![tiny(); 4]).unwrap();
    let s = NurbsSurface::new(ku(), ku(), net, Some(weights)).unwrap();
    let body = run(|cx| scx_make::nurbs_sheet(s, None, cx)).unwrap().body;
    assert!(body.vertices().all(|v| v.point().z == 0.0));
    for unit in [LengthUnit::Millimetre, LengthUnit::Inch] {
        let part = Part::new("light", vec![Body::new("light", &body)]);
        let header = Header::default().in_unit(unit);
        let w = run(|cx| write(&document(), &header, &part, cx)).unwrap();
        let root = Node::read(&kept(&format!("light-{unit:?}"), w.into_parts().0));
        let doc = Doc::new(&root);
        let heights = |n: &Node| n.at("CPs").numbers().into_iter().skip(2).step_by(3);
        let face: Vec<f64> = heights(root.named("Nurbs23Core")[0]).collect();
        let edges = root.named("Edge");
        assert_eq!((face.len(), edges.len()), (4, 4));
        for e in edges {
            let says = e.given("tolerance").map_or(0.0, |t| t.parse().unwrap());
            assert!(says < 1e-12, "{says} stated");
            for v in ["VertexBeg", "VertexEnd"] {
                let z = doc.vertex(e.at(v))[2];
                for f in &face {
                    assert!((f - z).abs() <= says, "{unit:?}: {f} {z}, {says} stated");
                }
            }
        }
    }
}
