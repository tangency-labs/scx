// Written for solidcorex. Apache-2.0.
//! The document's elements, in the order the schemas' sequences give.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use super::element::{El, Text};
use super::geometry::{Axes, Curve, Shape, V3};
use super::model::{BodyOut, EdgeOut, FaceOut, LoopOut, Marked, Model, ShellOut, VertexOut};
use super::requirements::Sections;
use super::xml::Writer;
use super::{Header, LengthUnit, Part};
use crate::error::QifError;
use crate::uuid::Uuid;
use crate::{NAMESPACE, VERSION};

type R = Result<(), QifError>;

/// The name of the attribute that holds an entity's persistent identifier.
pub(crate) const PERSISTENT_ID: &str = "PersistentId";

/// What a document says.
pub(super) struct Document<'a> {
    pub uuid: &'a Uuid,
    pub header: &'a Header,
    /// Lines after the description.
    pub notes: &'a [String],
    pub part: &'a Part<'a>,
    pub part_id: u32,
    pub id_max: u32,
    pub model: &'a Model,
    pub requirements: &'a Sections,
}

/// The text of `d`.
pub(super) fn document(d: &Document<'_>) -> Result<String, QifError> {
    let mut x = Xml(Writer::new()?, d.header.unit);
    x.0.start("QIFDocument")?;
    x.0.attribute("xmlns", NAMESPACE)?;
    x.0.attribute("versionQIF", VERSION)?;
    x.0.attribute("idMax", &d.id_max.to_string())?;
    x.0.leaf("QPId", d.uuid.as_str())?;
    if !d.header.created.is_empty() {
        x.element("Version", &[], |x| {
            x.0.leaf("TimeCreated", &d.header.created)
        })?;
    }
    x.element("Header", &[], |x| header(x, d))?;
    let r = d.requirements;
    x.tree(r.standards.as_ref())?;
    x.element("FileUnits", &[], |x| {
        x.element("PrimaryUnits", &[], |x| {
            unit(x, "AngularUnit", "radian", "radian", None)?;
            let (name, metres) = x.1.stated();
            unit(x, "LinearUnit", "meter", name, Some(metres))
        })
    })?;
    for e in [&r.datums, &r.targets, &r.frames] {
        x.tree(e.as_ref())?;
    }
    x.element("Product", &[], |x| product(x, d))?;
    for e in [&r.features, &r.zones, &r.characteristics] {
        x.tree(e.as_ref())?;
    }
    x.0.end()?;
    x.0.finish()
}

fn header(x: &mut Xml, d: &Document<'_>) -> R {
    let h = d.header;
    x.element("Application", &[], |x| {
        let name = if h.application.is_empty() {
            "solidcorex"
        } else {
            &h.application
        };
        x.0.leaf("Name", name)
    })?;
    if !h.author.is_empty() || !h.organization.is_empty() {
        x.element("Author", &[], |x| {
            x.some("Name", &h.author)?;
            x.some("Organization", &h.organization)
        })?;
    }
    let lines: Vec<&str> = Some(h.description.as_str())
        .filter(|t| !t.is_empty())
        .into_iter()
        .chain(d.notes.iter().map(String::as_str))
        .collect();
    x.some("Description", &lines.join("\n"))
}

/// A unit and what it is of its SI unit.
fn unit(x: &mut Xml, element: &str, si: &str, name: &str, factor: Option<&str>) -> R {
    x.element(element, &[], |x| {
        x.0.leaf("SIUnitName", si)?;
        x.0.leaf("UnitName", name)?;
        match factor {
            Some(f) => x.element("UnitConversion", &[], |x| x.0.leaf("Factor", f)),
            None => Ok(()),
        }
    })
}

fn product(x: &mut Xml, d: &Document<'_>) -> R {
    let m = d.model;
    x.element("GeometrySet", &[], |x| {
        x.set("PointSet", &m.points, |x, (id, p)| {
            x.element("Point", &[("id", &id.to_string())], |x| {
                x.0.leaf("XYZ", &x.point(*p))
            })
        })?;
        x.set("Curve13Set", &m.curves, |x, (id, c)| curve(x, *id, c))?;
        x.set("SurfaceSet", &m.surfaces, |x, (id, s)| surface(x, *id, s))
    })?;
    x.element("TopologySet", &[], |x| {
        x.set("VertexSet", &m.vertices, vertex)?;
        x.set("EdgeSet", &m.edges, edge)?;
        x.set("LoopSet", &m.loops, loop_)?;
        x.set("FaceSet", &m.faces, face)?;
        x.set("ShellSet", &m.shells, shell)?;
        x.set("BodySet", &m.bodies, body)
    })?;
    x.element("PartSet", &[("n", "1")], |x| part(x, d))?;
    x.element("RootPart", &[], |x| x.0.leaf("Id", &d.part_id.to_string()))
}

fn part(x: &mut Xml, d: &Document<'_>) -> R {
    let p = d.part;
    x.element("Part", &[("id", &d.part_id.to_string())], |x| {
        if !p.name.is_empty() {
            x.element("Header", &[], |x| x.0.leaf("Name", p.name))?;
        }
        if let Some(uuid) = &p.uuid {
            x.0.leaf("UUID", uuid.as_str())?;
        }
        x.some("ModelNumber", p.number)?;
        x.some("Version", p.version)?;
        for e in &d.requirements.of_part {
            x.tree(Some(e))?;
        }
        let bodies: Vec<u32> = d.model.bodies.iter().map(|b| b.id).collect();
        x.ids("BodyIds", &bodies)
    })
}

fn curve(x: &mut Xml, id: u32, c: &Curve) -> R {
    let whole = |x: &mut Xml, kind: &str, domain: [f64; 2], inside: &dyn Fn(&mut Xml) -> R| {
        x.element(kind, &[("id", &id.to_string())], |x| {
            x.element(
                &format!("{kind}Core"),
                &[("domain", &list(&domain))],
                inside,
            )
        })
    };
    let axes = |x: &mut Xml, f: &Axes| -> R {
        x.0.leaf("Center", &x.point(f.origin))?;
        x.0.leaf("DirBeg", &vector(f.x))?;
        x.0.leaf("Normal", &vector(f.z))
    };
    match c {
        Curve::Segment { ends: [a, b] } => whole(x, "Segment13", [0.0, 1.0], &|x| {
            x.0.leaf("StartPoint", &x.point(*a))?;
            x.0.leaf("EndPoint", &x.point(*b))
        }),
        Curve::Arc {
            radius,
            frame,
            domain,
        } => whole(x, "ArcCircular13", *domain, &|x| {
            x.0.leaf("Radius", &x.length(*radius))?;
            axes(x, frame)
        }),
        Curve::Ellipse {
            semi: [a, b],
            frame,
            domain,
        } => x.element("ArcConic13", &[("id", &id.to_string())], |x| {
            let given = [("domain", &*list(domain)), ("form", "ELLIPSE")];
            x.element("ArcConic13Core", &given, |x| {
                x.0.leaf("A", &x.length(*a))?;
                x.0.leaf("B", &x.length(*b))?;
                axes(x, frame)
            })
        }),
        Curve::Nurbs {
            order,
            knots,
            points,
            weights,
            domain,
        } => whole(x, "Nurbs13", *domain, &|x| {
            x.0.leaf("Order", &order.to_string())?;
            x.numbers("Knots", knots)?;
            x.points("CPs", points)?;
            weights.as_ref().map_or(Ok(()), |w| x.numbers("Weights", w))
        }),
    }
}

fn surface(x: &mut Xml, id: u32, s: &Shape) -> R {
    let id = id.to_string();
    let whole =
        |x: &mut Xml, kind: &str, given: &[(&str, &str)], inside: &dyn Fn(&mut Xml) -> R| {
            x.element(kind, &[("id", &id)], |x| {
                x.element(&format!("{kind}Core"), given, inside)
            })
        };
    let axis = |x: &mut Xml, f: &Axes| {
        x.element("Axis", &[], |x| {
            x.0.leaf("AxisPoint", &x.point(f.origin))?;
            x.0.leaf("Direction", &vector(f.z))
        })
    };
    let round = |x: &mut Xml, f: &Axes| {
        x.element("Sweep", &[], |x| {
            x.0.leaf("DirBeg", &vector(f.x))?;
            x.0.leaf("DomainAngle", &list(&[0.0, TAU]))
        })
    };
    match s {
        Shape::Plane {
            frame,
            domain: [u, v],
        } => {
            let [u, v] = [u, v].map(|d| list(&d.map(|t| x.1.of_mm(t))));
            let given = [("domainU", &*u), ("domainV", &*v)];
            whole(x, "Plane23", &given, &|x| {
                x.0.leaf("Origin", &x.point(frame.origin))?;
                x.0.leaf("DirU", &vector(frame.x))?;
                x.0.leaf("DirV", &vector(frame.y()))
            })
        }
        Shape::Cylinder {
            frame,
            diameter,
            length,
        } => whole(x, "Cylinder23", &[], &|x| {
            x.0.leaf("Diameter", &x.length(*diameter))?;
            x.0.leaf("Length", &x.length(*length))?;
            axis(x, frame)?;
            round(x, frame)
        }),
        Shape::Cone {
            frame,
            diameters: [bottom, top],
            length,
        } => whole(x, "Cone23", &[], &|x| {
            x.0.leaf("DiameterBottom", &x.length(*bottom))?;
            x.0.leaf("DiameterTop", &x.length(*top))?;
            x.0.leaf("Length", &x.length(*length))?;
            axis(x, frame)?;
            round(x, frame)
        }),
        Shape::Sphere { frame, diameter } => whole(x, "Sphere23", &[], &|x| {
            x.0.leaf("Diameter", &x.length(*diameter))?;
            x.0.leaf("Location", &x.point(frame.origin))?;
            x.element("LatitudeLongitudeSweep", &[], |x| {
                x.0.leaf("DirMeridianPrime", &vector(frame.x))?;
                x.0.leaf("DomainLatitude", &list(&[-FRAC_PI_2, FRAC_PI_2]))?;
                x.0.leaf("DomainLongitude", &list(&[0.0, TAU]))?;
                x.0.leaf("DirNorthPole", &vector(frame.z))
            })
        }),
        Shape::Torus {
            frame,
            major,
            minor,
        } => whole(x, "Torus23", &[], &|x| {
            x.0.leaf("DiameterMinor", &x.length(*minor))?;
            x.0.leaf("DiameterMajor", &x.length(*major))?;
            axis(x, frame)?;
            x.element("LatitudeLongitudeSweep", &[], |x| {
                x.0.leaf("DirMeridianPrime", &vector(frame.x))?;
                x.0.leaf("DomainLatitude", &list(&[-PI, PI]))?;
                x.0.leaf("DomainLongitude", &list(&[0.0, TAU]))
            })
        }),
        Shape::Nurbs {
            orders: [ou, ov],
            knots: [ku, kv],
            points,
            weights,
        } => whole(x, "Nurbs23", &[], &|x| {
            x.0.leaf("OrderU", &ou.to_string())?;
            x.0.leaf("OrderV", &ov.to_string())?;
            x.numbers("KnotsU", ku)?;
            x.numbers("KnotsV", kv)?;
            x.points("CPs", points)?;
            weights.as_ref().map_or(Ok(()), |w| x.numbers("Weights", w))
        }),
    }
}

fn vertex(x: &mut Xml, v: &Marked<VertexOut>) -> R {
    let given = [tolerance(x, v.what.tolerance)];
    x.marked("Vertex", v, &given, |x| x.reference("Point", v.what.point))
}

fn edge(x: &mut Xml, e: &Marked<EdgeOut>) -> R {
    let given = [tolerance(x, e.what.tolerance)];
    x.marked("Edge", e, &given, |x| {
        x.reference("Curve", e.what.curve)?;
        x.reference("VertexBeg", e.what.ends[0])?;
        x.reference("VertexEnd", e.what.ends[1])
    })
}

fn tolerance(x: &Xml, t: Option<f64>) -> (&'static str, Option<String>) {
    ("tolerance", t.map(|t| x.length(t)))
}

fn flag(name: &'static str, on: bool) -> (&'static str, Option<String>) {
    (name, Some(on.to_string()))
}

fn loop_(x: &mut Xml, l: &LoopOut) -> R {
    let form = if l.outer { "OUTER" } else { "INNER" };
    x.element("Loop", &[("id", &l.id.to_string()), ("form", form)], |x| {
        x.set("CoEdges", &l.edges, |x, (id, along)| {
            x.element("CoEdge", &[], |x| {
                let turned = (!along).to_string();
                x.element("EdgeOriented", &[("turned", &turned)], |x| {
                    x.0.leaf("Id", &id.to_string())
                })
            })
        })
    })
}

fn face(x: &mut Xml, f: &Marked<FaceOut>) -> R {
    let given = [
        flag("turned", f.what.turned),
        flag("hasOuter", f.what.has_outer),
    ];
    x.marked("Face", f, &given, |x| {
        x.reference("Surface", f.what.surface)?;
        x.ids("LoopIds", &f.what.loops)
    })
}

fn shell(x: &mut Xml, s: &Marked<ShellOut>) -> R {
    let given = [
        flag("closed", s.what.closed),
        ("form", Some(s.what.form.to_owned())),
    ];
    x.marked("Shell", s, &given, |x| x.ids("FaceIds", &s.what.faces))
}

fn body(x: &mut Xml, b: &Marked<BodyOut>) -> R {
    let label = Some(b.what.label.clone()).filter(|l| !l.is_empty());
    let given = [("label", label), ("form", Some(b.what.form.to_owned()))];
    x.marked("Body", b, &given, |x| {
        x.ids("ShellIds", &b.what.shells)?;
        x.ids("FaceIds", &b.what.faces)?;
        x.ids("LoopIds", &b.what.loops)?;
        x.ids("EdgeIds", &b.what.edges)?;
        x.ids("VertexIds", &b.what.vertices)
    })
}

/// The shortest decimal text that reads back as `x`, with an exponent where that is shorter to
/// read (`xs:double`). A zero has no sign.
fn real(x: f64) -> String {
    let size = x.abs();
    if size == 0.0 {
        "0".to_owned()
    } else if (1e-5..1e16).contains(&size) {
        x.to_string()
    } else {
        format!("{x:e}")
    }
}

/// The shortest text without an exponent that reads back as `x` (`xs:decimal`).
pub(super) fn decimal(x: f64) -> String {
    if x == 0.0 {
        "0".to_owned()
    } else {
        x.to_string()
    }
}

pub(super) fn list(xs: &[f64]) -> String {
    let texts: Vec<String> = xs.iter().map(|x| real(*x)).collect();
    texts.join(" ")
}

pub(super) fn vector(v: V3) -> String {
    list(&v)
}

/// The XML writer with the shapes QIF repeats, and the unit of the lengths it is given in mm.
struct Xml(Writer, LengthUnit);

impl Xml {
    fn length(&self, mm: f64) -> String {
        real(self.1.of_mm(mm))
    }

    fn point(&self, mm: V3) -> String {
        vector(mm.map(|x| self.1.of_mm(x)))
    }

    fn element(
        &mut self,
        name: &str,
        given: &[(&str, &str)],
        inside: impl FnOnce(&mut Self) -> R,
    ) -> R {
        self.0.start(name)?;
        for (n, v) in given {
            self.0.attribute(n, v)?;
        }
        inside(self)?;
        self.0.end()
    }

    /// `e` and everything in it.
    fn tree(&mut self, e: Option<&El>) -> R {
        let Some(e) = e else { return Ok(()) };
        self.0.start(&e.name)?;
        for (n, v) in &e.given {
            self.0.attribute(n, v)?;
        }
        match &e.text {
            Text::Plain(t) => self.0.text(t)?,
            Text::Length(mm) => self.0.text(&decimal(self.1.of_mm(*mm)))?,
            Text::Point(mm) => self.0.text(&self.point(*mm))?,
        }
        for c in &e.children {
            self.tree(Some(c))?;
        }
        self.0.end()
    }

    /// The text element `name`, unless it would be empty.
    fn some(&mut self, name: &str, text: &str) -> R {
        if text.is_empty() {
            Ok(())
        } else {
            self.0.leaf(name, text)
        }
    }

    /// The set `name` with its count, unless it would be empty.
    fn set<T>(&mut self, name: &str, items: &[T], each: impl Fn(&mut Self, &T) -> R) -> R {
        if items.is_empty() {
            return Ok(());
        }
        self.element(name, &[("n", &items.len().to_string())], |x| {
            items.iter().try_for_each(|i| each(x, i))
        })
    }

    fn reference(&mut self, name: &str, id: u32) -> R {
        self.element(name, &[], |x| x.0.leaf("Id", &id.to_string()))
    }

    fn ids(&mut self, name: &str, ids: &[u32]) -> R {
        self.set(name, ids, |x, id| x.0.leaf("Id", &id.to_string()))
    }

    fn counted(&mut self, name: &str, count: usize, text: &str) -> R {
        self.element(name, &[("count", &count.to_string())], |x| x.0.text(text))
    }

    fn numbers(&mut self, name: &str, xs: &[f64]) -> R {
        self.counted(name, xs.len(), &list(xs))
    }

    /// The list `name` of `points`, whose count is the points'.
    fn points(&mut self, name: &str, points: &[V3]) -> R {
        let unit = self.1;
        let all: Vec<f64> = points.iter().flatten().map(|x| unit.of_mm(*x)).collect();
        self.counted(name, points.len(), &list(&all))
    }

    /// An element with its number, its attributes that have a value and its persistent
    /// identifier.
    fn marked<T>(
        &mut self,
        name: &str,
        of: &Marked<T>,
        given: &[(&str, Option<String>)],
        inside: impl FnOnce(&mut Self) -> R,
    ) -> R {
        self.element(name, &[("id", &of.id.to_string())], |x| {
            for (n, v) in given {
                if let Some(v) = v {
                    x.0.attribute(n, v)?;
                }
            }
            if let Some(uuid) = &of.uuid {
                x.element("Attributes", &[("n", "1")], |x| {
                    x.element("AttributeQPId", &[("name", PERSISTENT_ID)], |x| {
                        x.0.leaf("Value", uuid.as_str())
                    })
                })?;
            }
            inside(x)
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// An accuracy is a length too. No body of the tests in `tests/qif` records one.
    #[test]
    fn a_recorded_accuracy_is_in_the_documents_unit() {
        for (unit, text) in [
            (LengthUnit::Millimetre, "0.0254"),
            (LengthUnit::Inch, "0.001"),
        ] {
            let x = Xml(Writer::new().unwrap(), unit);
            let (name, value) = tolerance(&x, Some(0.0254));
            assert_eq!((name, value.as_deref()), ("tolerance", Some(text)));
            assert_eq!(tolerance(&x, None).1, None);
        }
    }
}
