// Written for solidcorex. Apache-2.0.
//! The model as JSON text, written and read back with the standard library only.
//!
//! [`write()`] gives a [`Model`] as one line of JSON, or refuses it ([`WriteError`]); from that
//! text [`read`] gives the same model back, every number to the bit. The form is every field of
//! every type, named as the type names it, so the text reads as the Rust does.
//!
//! # The form
//!
//! - The model is an object: `"format": "scx-cadir-model/1"` ([`FORMAT`]), then `units`,
//!   `tolerance`, `description`, `bodies`, `regions`, `shells`, `faces`, `loops`, `coedges`,
//!   `edges`, `vertices`, `curves`, `surfaces`, each entity an object of its fields; and
//!   `sources`, where there are any, in the second form ("Definitions").
//! - A struct is an object with one key per field, in the field order of the type.
//! - An enum is `{"<variant>": <data>}` with the variant's name in lower case (`"line"`,
//!   `"bounded"`, `"classified"`); a variant with no data is its name alone (`"free"`,
//!   `"millimetre"`). A variant holding one value holds it directly (`{"curve": "c1"}`,
//!   `{"nurbs": {..}}`, `{"vertex": "v1"}`).
//! - [`Sense`] is `"forward"` or `"reversed"`; [`BodyKind`] is `"solid"`, `"sheet"`, `"wire"` or
//!   `"general"`.
//! - An `Option` that is `None` is `null`. A point, a direction or an interval is an array of
//!   numbers; a placement is its three rows; a NURBS net and its weights are arrays of rows.
//! - A length, a parameter or a weight is a JSON number: the shortest decimal that reads back to
//!   the same `f64` (as `serde_json` writes it: `1.0`, `0.25`, `1e-7`, `-0.0`). A degree is an
//!   integer. JSON has no infinity or NaN: [`write()`] refuses a model holding one
//!   ([`WriteError`]), naming where.
//! - Strings are JSON strings; `"`, `\` and control characters are escaped, everything else is
//!   written as it is (UTF-8).
//!
//! [`read`] takes any order of keys and any white space, ignores keys it does not know in a
//! text of [`FORMAT`], and takes a missing optional field as `None`. It refuses with a
//! [`ReadError`] naming where (`faces[3].loops`) anything else: text that is not JSON, nesting
//! past [`MAX_DEPTH`], a key given twice, another format, a required field missing or of the
//! wrong kind, a variant name it does not know (it never becomes
//! [`crate::CurveCarrier::Other`]), data on a variant that has none, a number out of `f64`'s
//! range. It checks the shape only, as the model's types do: ids may dangle and numbers may be
//! hostile; scx-cadir's reader judges the model.
//!
//! # Definitions
//!
//! A surface with a definition ([`crate::Defined`]) is `{"defined": {"net": ..,
//! "weighted": .., "definition": {"<kind>": ..}, "source": .., "placement": .., "map": ..,
//! "claim": ..}}`, and a curve held by the net of a line, a circle or an ellipse
//! ([`crate::definition::CurveForm`]) `{"form": {"exact": .., "net": .., "weighted": ..,
//! "within": ..}}`. A model that holds one, or anything else that came with them (points
//! multiplied by their weights, sources), is written as [`FORMAT_2`], which a reader from before
//! refuses by name; any other is [`FORMAT`], byte for byte as it always was.
//!
//! In a text of [`FORMAT_2`] a key [`read`] does not know refuses the text by name, in the records
//! [`FORMAT`] has too. So whatever is added gets a format name of its own, which a reader that
//! does not know it refuses. What a text says may still be wrong or name nothing
//! ([`crate::definition::faults`] finds some of it).
//!
//! Any JSON library reads the text. [`read`] is stricter than most: a key given twice is refused,
//! and nesting is limited to [`MAX_DEPTH`].

use core::fmt::{self, Write as _};
use std::collections::BTreeSet;
use std::sync::OnceLock;

mod definition;

use crate::definition::Source;
use crate::geometry::{
    Curve, CurveCarrier, Frame, NurbsCurve, NurbsPcurve, NurbsSurface, Pcurve, Placement, Surface,
    SurfaceCarrier,
};
use crate::model::{
    Body, BodyKind, Boundary, Coedge, Edge, EdgeCarrier, Face, FaceLoops, LengthUnit, Loop, Model,
    Region, Sense, Shell, Vertex,
};

/// The form's name and version, written as the model's `"format"`.
pub const FORMAT: &str = "scx-cadir-model/1";

/// The form's name and version for a model that holds a definition, or what comes with one.
pub const FORMAT_2: &str = "scx-cadir-model/2";

/// How deep arrays and objects may nest in text [`read`] takes. Without a
/// definition the deepest the form writes is 8 (a NURBS surface's control point: the model, its
/// surfaces, a surface, its carrier, the `nurbs` data, the net, a row, the point), and with one
/// 15 (a control point of a support's foot, in a source); anything much deeper is not this form,
/// and the limit keeps hostile text from exhausting the stack.
pub const MAX_DEPTH: usize = 32;

/// The most sources a model's text may hold.
pub const MAX_SOURCES: usize = 4096;

/// Why [`write()`] gave no text.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum WriteError {
    /// A number that is not finite (JSON has no infinity or NaN).
    NotFinite {
        /// Where it is, as `vertices[2].point[0]`.
        at: String,
        /// The number.
        value: f64,
    },
    /// A model has more than [`MAX_SOURCES`] sources: how many.
    Sources(usize),
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { at, value } => {
                write!(
                    f,
                    "{at}: the number {value} is not finite, which JSON cannot hold"
                )
            }
            Self::Sources(n) => write!(f, "{n} sources, past {MAX_SOURCES}"),
        }
    }
}

impl core::error::Error for WriteError {}

/// Why [`read`] gave no model: where, and what is wrong there.
#[derive(Clone, Debug, PartialEq)]
pub struct ReadError {
    /// A field path such as `faces[3].loops`, empty for the model itself or for invalid JSON.
    /// For [a repeated key](ReadCause::DuplicateKey), `byte N` gives the zero-based offset
    /// of the second key's opening quote in the input.
    pub at: String,
    /// What is wrong there.
    pub cause: ReadCause,
}

/// What [`read`] found wrong.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ReadCause {
    /// The text is not JSON: at byte `offset`, `expected` was expected.
    Syntax {
        /// The byte offset in the text.
        offset: usize,
        /// What was expected there.
        expected: &'static str,
    },
    /// Arrays and objects nest deeper than [`MAX_DEPTH`], at byte `offset`.
    TooDeep {
        /// The byte offset in the text.
        offset: usize,
    },
    /// An object gives the key twice.
    DuplicateKey(String),
    /// The model's `"format"` is not [`FORMAT`] or [`FORMAT_2`], or is [`FORMAT`] and the model
    /// holds what only [`FORMAT_2`] has: what it is, if a string.
    Format(Option<String>),
    /// A required field is missing.
    Missing(&'static str),
    /// A value is of the wrong kind: what was expected.
    Expected(&'static str),
    /// An enum's variant name the form does not have.
    UnknownVariant(String),
    /// An array of the wrong length.
    Length {
        /// The length the form has there.
        expected: usize,
        /// The length given.
        found: usize,
    },
    /// A number past `f64`'s range.
    OutOfRange(String),
    /// A text of [`FORMAT_2`] holds a key the form does not have.
    UnknownKey(String),
    /// The model has more than [`MAX_SOURCES`] sources: how many.
    Sources(usize),
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if !self.at.is_empty() {
            write!(f, "{}: ", self.at)?;
        }
        match &self.cause {
            ReadCause::Syntax { offset, expected } => {
                write!(f, "not JSON: {expected} expected at byte {offset}")
            }
            ReadCause::TooDeep { offset } => {
                write!(f, "nested deeper than {MAX_DEPTH} at byte {offset}")
            }
            ReadCause::DuplicateKey(k) => write!(f, "the key `{k}` is given twice"),
            ReadCause::Format(Some(s)) if s == FORMAT => {
                write!(f, "a {FORMAT} model holds what only {FORMAT_2} has")
            }
            ReadCause::Format(Some(s)) => write!(f, "not a {FORMAT} model (format `{s}`)"),
            ReadCause::Format(None) => write!(f, "not a {FORMAT} model (no format)"),
            ReadCause::Missing(k) => write!(f, "`{k}` is missing"),
            ReadCause::Expected(what) => write!(f, "{what} expected"),
            ReadCause::UnknownVariant(v) => write!(f, "no kind `{v}` here"),
            ReadCause::Length { expected, found } => {
                write!(f, "{found} values where {expected} belong")
            }
            ReadCause::OutOfRange(n) => write!(f, "the number {n} is past f64's range"),
            ReadCause::UnknownKey(k) => write!(f, "no field `{k}` here"),
            ReadCause::Sources(n) => write!(f, "{n} sources, past {MAX_SOURCES}"),
        }
    }
}

impl core::error::Error for ReadError {}

/// `model` as one line of JSON in the form of the module doc.
///
/// # Errors
///
/// [`WriteError::NotFinite`]: a number that is infinite or NaN, naming where.
/// [`WriteError::Sources`]: more than [`MAX_SOURCES`] sources.
pub fn write(model: &Model) -> Result<String, WriteError> {
    let mut w = Writer::default();
    w.model(model)?;
    Ok(w.out)
}

/// The model `text` gives, in the form of the module doc.
///
/// # Errors
///
/// [`ReadError`]: where the text is not JSON or not this form, and why.
pub fn read(text: &str) -> Result<Model, ReadError> {
    let mut p = Parser {
        text: text.as_bytes(),
        pos: 0,
    };
    p.space();
    let v = p.value(0)?;
    p.space();
    if p.pos != p.text.len() {
        return Err(p.syntax("the end of the text"));
    }
    model_of(&v)
}

// ---------------------------------------------------------------------------------------------
// Writing

/// Where the writer is, for [`WriteError::NotFinite`].
#[derive(Clone, Copy)]
enum Seg {
    Key(&'static str),
    Index(usize),
}

#[derive(Default)]
struct Writer {
    out: String,
    at: Vec<Seg>,
    /// Whether the current array or object has had an element (one flag per open level).
    first: Vec<bool>,
}

type W = Result<(), WriteError>;

impl Writer {
    fn path(&self) -> String {
        let mut s = String::new();
        for seg in &self.at {
            match seg {
                Seg::Key(k) => {
                    if !s.is_empty() {
                        s.push('.');
                    }
                    s.push_str(k);
                }
                Seg::Index(i) => {
                    write!(s, "[{i}]").unwrap_or(());
                }
            }
        }
        s
    }

    fn sep(&mut self) {
        if let Some(first) = self.first.last_mut() {
            if *first {
                *first = false;
            } else {
                self.out.push(',');
            }
        }
    }

    fn open(&mut self, c: char) {
        self.out.push(c);
        self.first.push(true);
    }

    fn close(&mut self, c: char) {
        self.out.push(c);
        self.first.pop();
    }

    /// A field: its key, then `f` writes its value.
    fn field(&mut self, key: &'static str, f: impl FnOnce(&mut Self) -> W) -> W {
        self.sep();
        string(&mut self.out, key);
        self.out.push(':');
        self.at.push(Seg::Key(key));
        // A value written here is the field's: no separator of its own.
        self.first.push(true);
        let r = f(self);
        self.first.pop();
        self.at.pop();
        r
    }

    /// An object: `f` writes its fields.
    fn object(&mut self, f: impl FnOnce(&mut Self) -> W) -> W {
        self.sep();
        self.open('{');
        let r = f(self);
        self.close('}');
        r
    }

    /// `{"<tag>": <f's value>}`.
    fn variant(&mut self, tag: &'static str, f: impl FnOnce(&mut Self) -> W) -> W {
        self.object(|w| w.field(tag, f))
    }

    /// An array of `items`, each written by `f`.
    fn array<T>(&mut self, items: &[T], mut f: impl FnMut(&mut Self, &T) -> W) -> W {
        self.sep();
        self.open('[');
        for (i, item) in items.iter().enumerate() {
            self.at.push(Seg::Index(i));
            let r = f(self, item);
            self.at.pop();
            if let Err(e) = r {
                self.close(']');
                return Err(e);
            }
        }
        self.close(']');
        Ok(())
    }

    // Every value writer has one signature, so the field closures compose alike.
    #[allow(clippy::unnecessary_wraps)]
    fn str(&mut self, s: &str) -> W {
        self.sep();
        string(&mut self.out, s);
        Ok(())
    }

    // Every value writer has one signature, so the field closures compose alike.
    #[allow(clippy::unnecessary_wraps)]
    fn raw(&mut self, s: &str) -> W {
        self.sep();
        self.out.push_str(s);
        Ok(())
    }

    fn null(&mut self) -> W {
        self.raw("null")
    }

    fn bool(&mut self, b: bool) -> W {
        self.raw(if b { "true" } else { "false" })
    }

    // Every value writer has one signature, so the field closures compose alike.
    #[allow(clippy::unnecessary_wraps)]
    fn uint(&mut self, n: u32) -> W {
        self.sep();
        write!(self.out, "{n}").unwrap_or(());
        Ok(())
    }

    fn num(&mut self, v: f64) -> W {
        if !v.is_finite() {
            return Err(WriteError::NotFinite {
                at: self.path(),
                value: v,
            });
        }
        self.sep();
        number(&mut self.out, v);
        Ok(())
    }

    fn opt_num(&mut self, v: Option<f64>) -> W {
        match v {
            Some(v) => self.num(v),
            None => self.null(),
        }
    }

    fn nums(&mut self, vs: &[f64]) -> W {
        self.array(vs, |w, v| w.num(*v))
    }

    fn points<const N: usize>(&mut self, ps: &[[f64; N]]) -> W {
        self.array(ps, |w, p| w.nums(p))
    }

    fn strs(&mut self, ss: &[String]) -> W {
        self.array(ss, |w, s| w.str(s))
    }

    fn sense(&mut self, s: Sense) -> W {
        self.str(sense_name(s))
    }

    fn frame(&mut self, f: &Frame) -> W {
        self.object(|w| {
            w.field("origin", |w| w.nums(&f.origin))?;
            w.field("axis", |w| w.nums(&f.axis))?;
            w.field("x", |w| w.nums(&f.x))
        })
    }

    fn placement(&mut self, p: &Placement) -> W {
        self.array(&p.rows, |w, r| w.nums(r))
    }

    fn model(&mut self, m: &Model) -> W {
        self.object(|w| {
            w.field("format", |w| {
                w.str(if second_form(m) { FORMAT_2 } else { FORMAT })
            })?;
            w.field("units", |w| w.units(&m.units))?;
            w.field("tolerance", |w| w.opt_num(m.tolerance))?;
            w.field("description", |w| w.strs(&m.description))?;
            w.field("bodies", |w| w.array(&m.bodies, Self::body))?;
            w.field("regions", |w| w.array(&m.regions, Self::region))?;
            w.field("shells", |w| w.array(&m.shells, Self::shell))?;
            w.field("faces", |w| w.array(&m.faces, Self::face))?;
            w.field("loops", |w| w.array(&m.loops, Self::loop_))?;
            w.field("coedges", |w| w.array(&m.coedges, Self::coedge))?;
            w.field("edges", |w| w.array(&m.edges, Self::edge))?;
            w.field("vertices", |w| w.array(&m.vertices, Self::vertex))?;
            w.field("curves", |w| w.array(&m.curves, Self::curve))?;
            w.field("surfaces", |w| w.array(&m.surfaces, Self::surface))?;
            if m.sources.is_empty() {
                return Ok(());
            }
            if m.sources.len() > MAX_SOURCES {
                return Err(WriteError::Sources(m.sources.len()));
            }
            w.field("sources", |w| w.array(&m.sources, definition::put))
        })
    }

    fn units(&mut self, u: &LengthUnit) -> W {
        match u {
            LengthUnit::Millimetre => self.str("millimetre"),
            LengthUnit::Centimetre => self.str("centimetre"),
            LengthUnit::Metre => self.str("metre"),
            LengthUnit::Inch => self.str("inch"),
            LengthUnit::Foot => self.str("foot"),
            LengthUnit::Other { name, millimetres } => self.variant("other", |w| {
                w.object(|w| {
                    w.field("name", |w| w.str(name))?;
                    w.field("millimetres", |w| w.num(*millimetres))
                })
            }),
        }
    }

    fn body(&mut self, b: &Body) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&b.id))?;
            w.field("name", |w| match &b.name {
                Some(n) => w.str(n),
                None => w.null(),
            })?;
            w.field("kind", |w| w.str(body_kind_name(b.kind)))?;
            w.field("regions", |w| w.strs(&b.regions))?;
            w.field("placement", |w| match &b.placement {
                Some(p) => w.placement(p),
                None => w.null(),
            })
        })
    }

    fn region(&mut self, r: &Region) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&r.id))?;
            w.field("body", |w| w.str(&r.body))?;
            w.field("shells", |w| w.strs(&r.shells))
        })
    }

    fn shell(&mut self, s: &Shell) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&s.id))?;
            w.field("region", |w| w.str(&s.region))?;
            w.field("faces", |w| w.strs(&s.faces))?;
            w.field("wire_edges", |w| w.strs(&s.wire_edges))?;
            w.field("free_vertices", |w| w.strs(&s.free_vertices))
        })
    }

    fn face(&mut self, f: &Face) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&f.id))?;
            w.field("shell", |w| w.str(&f.shell))?;
            w.field("surface", |w| w.str(&f.surface))?;
            w.field("sense", |w| w.sense(f.sense))?;
            w.field("loops", |w| match &f.loops {
                FaceLoops::Unspecified(l) => w.variant("unspecified", |w| w.strs(l)),
                FaceLoops::Classified { outer, inner } => w.variant("classified", |w| {
                    w.object(|w| {
                        w.field("outer", |w| w.str(outer))?;
                        w.field("inner", |w| w.strs(inner))
                    })
                }),
            })?;
            w.field("tolerance", |w| w.opt_num(f.tolerance))
        })
    }

    fn loop_(&mut self, l: &Loop) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&l.id))?;
            w.field("face", |w| w.str(&l.face))?;
            w.field("boundary", |w| match &l.boundary {
                Boundary::Vertex(v) => w.variant("vertex", |w| w.str(v)),
                Boundary::Ring(c) => w.variant("ring", |w| w.strs(c)),
            })
        })
    }

    fn coedge(&mut self, c: &Coedge) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&c.id))?;
            w.field("owner_loop", |w| w.str(&c.owner_loop))?;
            w.field("edge", |w| w.str(&c.edge))?;
            w.field("sense", |w| w.sense(c.sense))?;
            w.field("pcurve", |w| match &c.pcurve {
                Some(p) => w.pcurve(p),
                None => w.null(),
            })
        })
    }

    fn pcurve(&mut self, p: &Pcurve) -> W {
        match p {
            Pcurve::Line { origin, direction } => self.variant("line", |w| {
                w.object(|w| {
                    w.field("origin", |w| w.nums(origin))?;
                    w.field("direction", |w| w.nums(direction))
                })
            }),
            Pcurve::Circle {
                centre,
                x,
                radius,
                sense,
            } => self.variant("circle", |w| {
                w.object(|w| {
                    w.field("centre", |w| w.nums(centre))?;
                    w.field("x", |w| w.nums(x))?;
                    w.field("radius", |w| w.num(*radius))?;
                    w.field("sense", |w| w.sense(*sense))
                })
            }),
            Pcurve::Ellipse {
                centre,
                x,
                major,
                minor,
                sense,
            } => self.variant("ellipse", |w| {
                w.object(|w| {
                    w.field("centre", |w| w.nums(centre))?;
                    w.field("x", |w| w.nums(x))?;
                    w.field("major", |w| w.num(*major))?;
                    w.field("minor", |w| w.num(*minor))?;
                    w.field("sense", |w| w.sense(*sense))
                })
            }),
            Pcurve::Nurbs(n) => self.variant("nurbs", |w| w.nurbs_pcurve(n)),
            Pcurve::NurbsWeighted(n) => self.variant("nurbs_weighted", |w| w.nurbs_pcurve(n)),
        }
    }

    fn nurbs_pcurve(&mut self, n: &NurbsPcurve) -> W {
        self.object(|w| {
            w.field("degree", |w| w.uint(n.degree))?;
            w.field("knots", |w| w.nums(&n.knots))?;
            w.field("points", |w| w.points(&n.points))?;
            w.field("weights", |w| match &n.weights {
                Some(ws) => w.nums(ws),
                None => w.null(),
            })
        })
    }

    fn edge(&mut self, e: &Edge) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&e.id))?;
            w.field("carrier", |w| match &e.carrier {
                EdgeCarrier::Free => w.str("free"),
                EdgeCarrier::Endpoints(t) => w.variant("endpoints", |w| w.nums(t)),
                EdgeCarrier::Curve(c) => w.variant("curve", |w| w.str(c)),
                EdgeCarrier::Bounded { curve, interval } => w.variant("bounded", |w| {
                    w.object(|w| {
                        w.field("curve", |w| w.str(curve))?;
                        w.field("interval", |w| w.nums(interval))
                    })
                }),
            })?;
            w.field("start", |w| w.str(&e.start))?;
            w.field("end", |w| w.str(&e.end))?;
            w.field("tolerance", |w| w.opt_num(e.tolerance))
        })
    }

    fn vertex(&mut self, v: &Vertex) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&v.id))?;
            w.field("point", |w| w.nums(&v.point))?;
            w.field("tolerance", |w| w.opt_num(v.tolerance))
        })
    }

    fn curve(&mut self, c: &Curve) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&c.id))?;
            w.field("carrier", |w| w.curve_carrier(&c.carrier))
        })
    }

    fn nurbs_curve(&mut self, n: &NurbsCurve) -> W {
        self.object(|w| {
            w.field("degree", |w| w.uint(n.degree))?;
            w.field("knots", |w| w.nums(&n.knots))?;
            w.field("points", |w| w.points(&n.points))?;
            w.field("weights", |w| match &n.weights {
                Some(ws) => w.nums(ws),
                None => w.null(),
            })?;
            w.field("periodic", |w| w.bool(n.periodic))
        })
    }

    fn curve_carrier(&mut self, c: &CurveCarrier) -> W {
        match c {
            CurveCarrier::Line { origin, direction } => self.variant("line", |w| {
                w.object(|w| {
                    w.field("origin", |w| w.nums(origin))?;
                    w.field("direction", |w| w.nums(direction))
                })
            }),
            CurveCarrier::Circle { frame, radius } => self.variant("circle", |w| {
                w.object(|w| {
                    w.field("frame", |w| w.frame(frame))?;
                    w.field("radius", |w| w.num(*radius))
                })
            }),
            CurveCarrier::Ellipse {
                frame,
                major,
                minor,
            } => self.variant("ellipse", |w| w.conic(frame, *major, *minor)),
            CurveCarrier::Parabola { frame, focal } => self.variant("parabola", |w| {
                w.object(|w| {
                    w.field("frame", |w| w.frame(frame))?;
                    w.field("focal", |w| w.num(*focal))
                })
            }),
            CurveCarrier::Hyperbola {
                frame,
                major,
                minor,
            } => self.variant("hyperbola", |w| w.conic(frame, *major, *minor)),
            CurveCarrier::Nurbs(n) => self.variant("nurbs", |w| w.nurbs_curve(n)),
            CurveCarrier::NurbsWeighted(n) => self.variant("nurbs_weighted", |w| w.nurbs_curve(n)),
            CurveCarrier::Form(f) => self.variant("form", |w| definition::put(w, &**f)),
            CurveCarrier::Polyline { points } => self.variant("polyline", |w| {
                w.object(|w| w.field("points", |w| w.points(points)))
            }),
            CurveCarrier::Degenerate { point } => self.variant("degenerate", |w| {
                w.object(|w| w.field("point", |w| w.nums(point)))
            }),
            CurveCarrier::Placed { basis, placement } => {
                self.variant("placed", |w| w.placed(basis, placement))
            }
            CurveCarrier::Other { kind } => {
                self.variant("other", |w| w.object(|w| w.field("kind", |w| w.str(kind))))
            }
        }
    }

    fn conic(&mut self, frame: &Frame, major: f64, minor: f64) -> W {
        self.object(|w| {
            w.field("frame", |w| w.frame(frame))?;
            w.field("major", |w| w.num(major))?;
            w.field("minor", |w| w.num(minor))
        })
    }

    fn placed(&mut self, basis: &str, placement: &Placement) -> W {
        self.object(|w| {
            w.field("basis", |w| w.str(basis))?;
            w.field("placement", |w| w.placement(placement))
        })
    }

    fn surface(&mut self, s: &Surface) -> W {
        self.object(|w| {
            w.field("id", |w| w.str(&s.id))?;
            w.field("carrier", |w| w.surface_carrier(&s.carrier))
        })
    }

    fn nurbs_surface(&mut self, n: &NurbsSurface) -> W {
        self.object(|w| {
            w.field("u_degree", |w| w.uint(n.u_degree))?;
            w.field("v_degree", |w| w.uint(n.v_degree))?;
            w.field("u_knots", |w| w.nums(&n.u_knots))?;
            w.field("v_knots", |w| w.nums(&n.v_knots))?;
            w.field("points", |w| w.array(&n.points, |w, r| w.points(r)))?;
            w.field("weights", |w| match &n.weights {
                Some(ws) => w.array(ws, |w, r| w.nums(r)),
                None => w.null(),
            })?;
            w.field("u_periodic", |w| w.bool(n.u_periodic))?;
            w.field("v_periodic", |w| w.bool(n.v_periodic))
        })
    }

    fn surface_carrier(&mut self, s: &SurfaceCarrier) -> W {
        match s {
            SurfaceCarrier::Plane { frame } => self.variant("plane", |w| {
                w.object(|w| w.field("frame", |w| w.frame(frame)))
            }),
            SurfaceCarrier::Cylinder { frame, radius } => self.variant("cylinder", |w| {
                w.object(|w| {
                    w.field("frame", |w| w.frame(frame))?;
                    w.field("radius", |w| w.num(*radius))
                })
            }),
            SurfaceCarrier::Cone {
                frame,
                radius,
                half_angle,
            } => self.variant("cone", |w| {
                w.object(|w| {
                    w.field("frame", |w| w.frame(frame))?;
                    w.field("radius", |w| w.num(*radius))?;
                    w.field("half_angle", |w| w.num(*half_angle))
                })
            }),
            SurfaceCarrier::Sphere { frame, radius } => self.variant("sphere", |w| {
                w.object(|w| {
                    w.field("frame", |w| w.frame(frame))?;
                    w.field("radius", |w| w.num(*radius))
                })
            }),
            SurfaceCarrier::Torus {
                frame,
                major,
                minor,
            } => self.variant("torus", |w| w.conic(frame, *major, *minor)),
            SurfaceCarrier::Nurbs(n) => self.variant("nurbs", |w| w.nurbs_surface(n)),
            SurfaceCarrier::NurbsWeighted(n) => {
                self.variant("nurbs_weighted", |w| w.nurbs_surface(n))
            }
            SurfaceCarrier::Defined(d) => self.variant("defined", |w| definition::put(w, &**d)),
            SurfaceCarrier::Extrusion { profile, vector } => self.variant("extrusion", |w| {
                w.object(|w| {
                    w.field("profile", |w| w.str(profile))?;
                    w.field("vector", |w| w.nums(vector))
                })
            }),
            SurfaceCarrier::Revolution {
                profile,
                origin,
                axis,
            } => self.variant("revolution", |w| {
                w.object(|w| {
                    w.field("profile", |w| w.str(profile))?;
                    w.field("origin", |w| w.nums(origin))?;
                    w.field("axis", |w| w.nums(axis))
                })
            }),
            SurfaceCarrier::Placed { basis, placement } => {
                self.variant("placed", |w| w.placed(basis, placement))
            }
            SurfaceCarrier::Other { kind } => {
                self.variant("other", |w| w.object(|w| w.field("kind", |w| w.str(kind))))
            }
        }
    }
}

/// Whether `m` holds what only [`FORMAT_2`] has.
fn second_form(m: &Model) -> bool {
    !m.sources.is_empty()
        || m.coedges
            .iter()
            .any(|c| matches!(c.pcurve, Some(Pcurve::NurbsWeighted(_))))
        || m.surfaces.iter().any(|s| {
            matches!(
                s.carrier,
                SurfaceCarrier::Defined(_) | SurfaceCarrier::NurbsWeighted(_)
            )
        })
        || m.curves.iter().any(|c| {
            matches!(
                c.carrier,
                CurveCarrier::NurbsWeighted(_) | CurveCarrier::Form(_)
            )
        })
}

fn sense_name(s: Sense) -> &'static str {
    match s {
        Sense::Forward => "forward",
        Sense::Reversed => "reversed",
    }
}

fn body_kind_name(k: BodyKind) -> &'static str {
    match k {
        BodyKind::Solid => "solid",
        BodyKind::Sheet => "sheet",
        BodyKind::Wire => "wire",
        BodyKind::General => "general",
    }
}

/// `s` as a JSON string: `"` and `\` escaped, control characters as `\b \f \n \r \t` or
/// `\u00xx` (as `serde_json` writes them), everything else as it is.
fn string(out: &mut String, s: &str) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{8}' => out.push_str("\\b"),
            '\u{c}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                write!(out, "\\u{:04x}", c as u32).unwrap_or(());
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

/// A finite `v` as the shortest decimal that reads back to it, laid out as `serde_json` (ryu)
/// lays it out: plain decimal with a fraction (`1.0`, `0.25`, `123.5`) for a decimal point
/// within 16 digits and past `1e-5`, else one digit, a fraction if any, and `e` with the
/// exponent (`1e-7`, `1.5e16`).
fn number(out: &mut String, v: f64) {
    // `{:e}` gives the shortest round-trip digits: `-1.2345e-7`, `0e0`.
    let sci = format!("{v:e}");
    let (mantissa, exp) = sci.split_once('e').unwrap_or((sci.as_str(), "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let (neg, mantissa) = match mantissa.strip_prefix('-') {
        Some(m) => (true, m),
        None => (false, mantissa),
    };
    let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
    let n = digits.len() as i32;
    // The decimal point sits after `kk` digits.
    let kk = exp + 1;
    if neg {
        out.push('-');
    }
    if (n..=16).contains(&kk) {
        out.push_str(&digits);
        for _ in n..kk {
            out.push('0');
        }
        out.push_str(".0");
    } else if 0 < kk && kk <= 16 {
        let (a, b) = digits.split_at(kk as usize);
        out.push_str(a);
        out.push('.');
        out.push_str(b);
    } else if -5 < kk && kk <= 0 {
        out.push_str("0.");
        for _ in kk..0 {
            out.push('0');
        }
        out.push_str(&digits);
    } else {
        let (a, b) = digits.split_at(1);
        out.push_str(a);
        if !b.is_empty() {
            out.push('.');
            out.push_str(b);
        }
        write!(out, "e{}", kk - 1).unwrap_or(());
    }
}

// ---------------------------------------------------------------------------------------------
// Parsing JSON

/// A JSON value. A number keeps its text, so a degree can be told from a length.
#[derive(Debug)]
enum Value {
    Null,
    Bool(bool),
    Number(String),
    String(String),
    Array(Vec<Value>),
    Object(Vec<Member>),
}

/// A key of an object and its value.
#[derive(Debug)]
struct Member {
    key: String,
    value: Value,
    /// Whether the form has asked for it: what is left at the end the form does not have.
    asked: OnceLock<()>,
}

struct Parser<'a> {
    text: &'a [u8],
    pos: usize,
}

fn fail<T>(at: &str, cause: ReadCause) -> Result<T, ReadError> {
    Err(ReadError {
        at: at.to_string(),
        cause,
    })
}

/// Whether `key` is one of `fields`' keys. The few keys of an object of the form are compared one
/// by one; past [`SCANNED`] they are kept in `seen`, so a long object takes a search for each key
/// and not a pass over all of those before it.
fn repeats(fields: &[Member], seen: &mut BTreeSet<String>, key: &str) -> bool {
    /// More keys than any object of the form has.
    const SCANNED: usize = 32;
    if fields.len() < SCANNED {
        return fields.iter().any(|m| m.key == key);
    }
    if seen.is_empty() {
        seen.extend(fields.iter().map(|m| m.key.clone()));
    }
    !seen.insert(key.to_owned())
}

impl Parser<'_> {
    fn syntax(&self, expected: &'static str) -> ReadError {
        ReadError {
            at: String::new(),
            cause: ReadCause::Syntax {
                offset: self.pos,
                expected,
            },
        }
    }

    fn peek(&self) -> Option<u8> {
        self.text.get(self.pos).copied()
    }

    fn space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            self.pos += 1;
        }
    }

    fn eat(&mut self, c: u8, expected: &'static str) -> Result<(), ReadError> {
        if self.peek() == Some(c) {
            self.pos += 1;
            Ok(())
        } else {
            Err(self.syntax(expected))
        }
    }

    fn word(&mut self, w: &'static str, v: Value) -> Result<Value, ReadError> {
        if self.text.get(self.pos..self.pos + w.len()) == Some(w.as_bytes()) {
            self.pos += w.len();
            Ok(v)
        } else {
            Err(self.syntax(w))
        }
    }

    fn value(&mut self, depth: usize) -> Result<Value, ReadError> {
        match self.peek() {
            Some(b'n') => self.word("null", Value::Null),
            Some(b't') => self.word("true", Value::Bool(true)),
            Some(b'f') => self.word("false", Value::Bool(false)),
            Some(b'"') => Ok(Value::String(self.string()?)),
            Some(b'-' | b'0'..=b'9') => self.number(),
            Some(b'[') => {
                if depth >= MAX_DEPTH {
                    return fail("", ReadCause::TooDeep { offset: self.pos });
                }
                self.pos += 1;
                let mut items = Vec::new();
                self.space();
                if self.peek() == Some(b']') {
                    self.pos += 1;
                    return Ok(Value::Array(items));
                }
                loop {
                    self.space();
                    items.push(self.value(depth + 1)?);
                    self.space();
                    match self.peek() {
                        Some(b',') => self.pos += 1,
                        Some(b']') => {
                            self.pos += 1;
                            return Ok(Value::Array(items));
                        }
                        _ => return Err(self.syntax("`,` or `]`")),
                    }
                }
            }
            Some(b'{') => {
                if depth >= MAX_DEPTH {
                    return fail("", ReadCause::TooDeep { offset: self.pos });
                }
                self.pos += 1;
                let mut fields: Vec<Member> = Vec::new();
                let mut seen = BTreeSet::new();
                self.space();
                if self.peek() == Some(b'}') {
                    self.pos += 1;
                    return Ok(Value::Object(fields));
                }
                loop {
                    self.space();
                    if self.peek() != Some(b'"') {
                        return Err(self.syntax("a key"));
                    }
                    let offset = self.pos;
                    let key = self.string()?;
                    if repeats(&fields, &mut seen, &key) {
                        return Err(ReadError {
                            at: format!("byte {offset}"),
                            cause: ReadCause::DuplicateKey(key),
                        });
                    }
                    self.space();
                    self.eat(b':', "`:`")?;
                    self.space();
                    fields.push(Member {
                        key,
                        value: self.value(depth + 1)?,
                        asked: OnceLock::new(),
                    });
                    self.space();
                    match self.peek() {
                        Some(b',') => self.pos += 1,
                        Some(b'}') => {
                            self.pos += 1;
                            return Ok(Value::Object(fields));
                        }
                        _ => return Err(self.syntax("`,` or `}`")),
                    }
                }
            }
            _ => Err(self.syntax("a value")),
        }
    }

    fn digits(&mut self) -> usize {
        let start = self.pos;
        while matches!(self.peek(), Some(b'0'..=b'9')) {
            self.pos += 1;
        }
        self.pos - start
    }

    /// A number as JSON writes one: `-? (0 | [1-9][0-9]*) (. [0-9]+)? ([eE] [+-]? [0-9]+)?`.
    fn number(&mut self) -> Result<Value, ReadError> {
        let start = self.pos;
        if self.peek() == Some(b'-') {
            self.pos += 1;
        }
        match self.peek() {
            Some(b'0') => self.pos += 1,
            Some(b'1'..=b'9') => {
                self.digits();
            }
            _ => return Err(self.syntax("a digit")),
        }
        if self.peek() == Some(b'.') {
            self.pos += 1;
            if self.digits() == 0 {
                return Err(self.syntax("a digit"));
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            self.pos += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            if self.digits() == 0 {
                return Err(self.syntax("a digit"));
            }
        }
        let text = self.text.get(start..self.pos).unwrap_or_default();
        Ok(Value::Number(String::from_utf8_lossy(text).into_owned()))
    }

    fn hex4(&mut self) -> Result<u32, ReadError> {
        let mut n = 0;
        for _ in 0..4 {
            let d = self
                .peek()
                .and_then(|c| char::from(c).to_digit(16))
                .ok_or_else(|| self.syntax("a hex digit"))?;
            n = n * 16 + d;
            self.pos += 1;
        }
        Ok(n)
    }

    fn string(&mut self) -> Result<String, ReadError> {
        self.eat(b'"', "`\"`")?;
        let mut bytes = Vec::new();
        loop {
            match self.peek() {
                None => return Err(self.syntax("`\"`")),
                Some(b'"') => {
                    self.pos += 1;
                    break;
                }
                Some(b'\\') => {
                    self.pos += 1;
                    let c = match self.peek() {
                        Some(b'"') => '"',
                        Some(b'\\') => '\\',
                        Some(b'/') => '/',
                        Some(b'b') => '\u{8}',
                        Some(b'f') => '\u{c}',
                        Some(b'n') => '\n',
                        Some(b'r') => '\r',
                        Some(b't') => '\t',
                        Some(b'u') => {
                            self.pos += 1;
                            let hi = self.hex4()?;
                            let code = if (0xD800..0xDC00).contains(&hi) {
                                if self.text.get(self.pos..self.pos + 2) != Some(b"\\u") {
                                    return Err(self.syntax("a low surrogate"));
                                }
                                self.pos += 2;
                                let lo = self.hex4()?;
                                if !(0xDC00..0xE000).contains(&lo) {
                                    return Err(self.syntax("a low surrogate"));
                                }
                                0x10000 + ((hi - 0xD800) << 10) + (lo - 0xDC00)
                            } else {
                                hi
                            };
                            let c =
                                char::from_u32(code).ok_or_else(|| self.syntax("a character"))?;
                            let mut buf = [0; 4];
                            bytes.extend_from_slice(c.encode_utf8(&mut buf).as_bytes());
                            continue;
                        }
                        _ => return Err(self.syntax("an escape")),
                    };
                    self.pos += 1;
                    let mut buf = [0; 4];
                    bytes.extend_from_slice(c.encode_utf8(&mut buf).as_bytes());
                }
                Some(c) if c < 0x20 => return Err(self.syntax("an escaped control character")),
                Some(c) => {
                    bytes.push(c);
                    self.pos += 1;
                }
            }
        }
        // The text is a `str` and every escape adds whole characters, so this cannot fail.
        String::from_utf8(bytes).map_err(|_| self.syntax("UTF-8"))
    }
}

// ---------------------------------------------------------------------------------------------
// Reading the model from JSON

type R<T> = Result<T, ReadError>;

fn child(at: &str, key: &str) -> String {
    if at.is_empty() {
        key.to_string()
    } else {
        format!("{at}.{key}")
    }
}

/// An object's fields.
fn obj<'a>(v: &'a Value, at: &str) -> R<&'a [Member]> {
    match v {
        Value::Object(f) => Ok(f),
        _ => fail(at, ReadCause::Expected("an object")),
    }
}

/// A field that may be missing.
fn get<'a>(o: &'a [Member], key: &str) -> Option<&'a Value> {
    let m = o.iter().find(|m| m.key == key)?;
    m.asked.get_or_init(|| ());
    Some(&m.value)
}

/// A required field and its path.
fn field<'a>(o: &'a [Member], key: &'static str, at: &str) -> R<(&'a Value, String)> {
    match get(o, key) {
        Some(v) => Ok((v, child(at, key))),
        None => fail(at, ReadCause::Missing(key)),
    }
}

/// A required field read by `f`.
fn req<T>(o: &[Member], key: &'static str, at: &str, f: impl FnOnce(&Value, &str) -> R<T>) -> R<T> {
    let (v, at) = field(o, key, at)?;
    f(v, &at)
}

/// A field that may be missing or `null`, read by `f`.
fn opt<T>(
    o: &[Member],
    key: &'static str,
    at: &str,
    f: impl FnOnce(&Value, &str) -> R<T>,
) -> R<Option<T>> {
    match get(o, key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => f(v, &child(at, key)).map(Some),
    }
}

fn f64_of(v: &Value, at: &str) -> R<f64> {
    let Value::Number(t) = v else {
        return fail(at, ReadCause::Expected("a number"));
    };
    match t.parse::<f64>() {
        Ok(x) if x.is_finite() => Ok(x),
        _ => fail(at, ReadCause::OutOfRange(t.clone())),
    }
}

fn degree_of(v: &Value, at: &str) -> R<u32> {
    match v {
        Value::Number(t) => t
            .parse::<u32>()
            .or_else(|_| fail(at, ReadCause::Expected("a degree (a whole number)"))),
        _ => fail(at, ReadCause::Expected("a degree (a whole number)")),
    }
}

fn bool_of(v: &Value, at: &str) -> R<bool> {
    match v {
        Value::Bool(b) => Ok(*b),
        _ => fail(at, ReadCause::Expected("true or false")),
    }
}

fn string_of(v: &Value, at: &str) -> R<String> {
    match v {
        Value::String(s) => Ok(s.clone()),
        _ => fail(at, ReadCause::Expected("a string")),
    }
}

fn list_of<T>(v: &Value, at: &str, mut f: impl FnMut(&Value, &str) -> R<T>) -> R<Vec<T>> {
    let Value::Array(items) = v else {
        return fail(at, ReadCause::Expected("an array"));
    };
    items
        .iter()
        .enumerate()
        .map(|(i, v)| f(v, &format!("{at}[{i}]")))
        .collect()
}

fn strings_of(v: &Value, at: &str) -> R<Vec<String>> {
    list_of(v, at, string_of)
}

fn floats_of(v: &Value, at: &str) -> R<Vec<f64>> {
    list_of(v, at, f64_of)
}

fn fixed<const N: usize>(v: &Value, at: &str) -> R<[f64; N]> {
    let xs = floats_of(v, at)?;
    let found = xs.len();
    xs.try_into()
        .or_else(|_| fail(at, ReadCause::Length { expected: N, found }))
}

fn points_of<const N: usize>(v: &Value, at: &str) -> R<Vec<[f64; N]>> {
    list_of(v, at, fixed::<N>)
}

/// An enum: its variant's name and data (`Null` for a variant written as its name alone).
fn variant_of<'a>(v: &'a Value, at: &str) -> R<(&'a str, &'a Value, String)> {
    match v {
        Value::String(t) => Ok((t.as_str(), &Value::Null, at.to_string())),
        Value::Object(f) => match f.as_slice() {
            [m] => {
                m.asked.get_or_init(|| ());
                Ok((m.key.as_str(), &m.value, child(at, &m.key)))
            }
            _ => fail(at, ReadCause::Expected("one kind")),
        },
        _ => fail(at, ReadCause::Expected("one kind")),
    }
}

fn unknown<T>(at: &str, tag: &str) -> R<T> {
    fail(at, ReadCause::UnknownVariant(tag.to_string()))
}

fn sense_of(v: &Value, at: &str) -> R<Sense> {
    match v {
        Value::String(s) if s == "forward" => Ok(Sense::Forward),
        Value::String(s) if s == "reversed" => Ok(Sense::Reversed),
        Value::String(s) => unknown(at, s),
        _ => fail(at, ReadCause::Expected("`forward` or `reversed`")),
    }
}

fn frame_of(v: &Value, at: &str) -> R<Frame> {
    let o = obj(v, at)?;
    Ok(Frame {
        origin: req(o, "origin", at, fixed)?,
        axis: req(o, "axis", at, fixed)?,
        x: req(o, "x", at, fixed)?,
    })
}

fn placement_of(v: &Value, at: &str) -> R<Placement> {
    let rows = list_of(v, at, fixed::<4>)?;
    let found = rows.len();
    let rows: [[f64; 4]; 3] = rows
        .try_into()
        .or_else(|_| fail(at, ReadCause::Length { expected: 3, found }))?;
    Ok(Placement { rows })
}

fn model_of(v: &Value) -> R<Model> {
    let at = "";
    let o = obj(v, at)?;
    let second = match get(o, "format") {
        Some(Value::String(s)) if s == FORMAT => false,
        Some(Value::String(s)) if s == FORMAT_2 => true,
        Some(Value::String(s)) => return fail(at, ReadCause::Format(Some(s.clone()))),
        _ => return fail(at, ReadCause::Format(None)),
    };
    let model = Model {
        units: req(o, "units", at, units_of)?,
        tolerance: opt(o, "tolerance", at, f64_of)?,
        description: req(o, "description", at, strings_of)?,
        bodies: req(o, "bodies", at, |v, at| list_of(v, at, body_of))?,
        regions: req(o, "regions", at, |v, at| list_of(v, at, region_of))?,
        shells: req(o, "shells", at, |v, at| list_of(v, at, shell_of))?,
        faces: req(o, "faces", at, |v, at| list_of(v, at, face_of))?,
        loops: req(o, "loops", at, |v, at| list_of(v, at, loop_of))?,
        coedges: req(o, "coedges", at, |v, at| list_of(v, at, coedge_of))?,
        edges: req(o, "edges", at, |v, at| list_of(v, at, edge_of))?,
        vertices: req(o, "vertices", at, |v, at| list_of(v, at, vertex_of))?,
        curves: req(o, "curves", at, |v, at| list_of(v, at, curve_of))?,
        surfaces: req(o, "surfaces", at, |v, at| list_of(v, at, surface_of))?,
        // Not a key of the first form: there it is ignored as any other.
        sources: if second {
            opt(o, "sources", at, sources_of)?.unwrap_or_default()
        } else {
            Vec::new()
        },
    };
    if !second && second_form(&model) {
        return fail(at, ReadCause::Format(Some(FORMAT.to_owned())));
    }
    if second && let Some((at, key)) = not_asked(v) {
        return fail(at.trim_start_matches('.'), ReadCause::UnknownKey(key));
    }
    Ok(model)
}

/// The first key in `v` that the form did not ask for, and where it is under `v`.
fn not_asked(v: &Value) -> Option<(String, String)> {
    match v {
        Value::Object(members) => members.iter().find_map(|m| {
            if m.asked.get().is_some() {
                not_asked(&m.value).map(|(at, key)| (format!(".{}{at}", m.key), key))
            } else {
                Some((String::new(), m.key.clone()))
            }
        }),
        Value::Array(items) => items
            .iter()
            .enumerate()
            .find_map(|(i, v)| not_asked(v).map(|(at, key)| (format!("[{i}]{at}"), key))),
        _ => None,
    }
}

fn sources_of(v: &Value, at: &str) -> R<Vec<Source>> {
    match v {
        Value::Array(all) if all.len() > MAX_SOURCES => fail(at, ReadCause::Sources(all.len())),
        _ => list_of(v, at, definition::take),
    }
}

/// `x`, a variant that holds nothing: `inner`, what the text gives with it, is nothing too.
fn alone<T>(x: T, inner: &Value, at: &str) -> R<T> {
    match inner {
        Value::Null => Ok(x),
        _ => fail(at, ReadCause::Expected("no data")),
    }
}

fn units_of(v: &Value, at: &str) -> R<LengthUnit> {
    let (tag, inner, at) = variant_of(v, at)?;
    let unit = match tag {
        "millimetre" => LengthUnit::Millimetre,
        "centimetre" => LengthUnit::Centimetre,
        "metre" => LengthUnit::Metre,
        "inch" => LengthUnit::Inch,
        "foot" => LengthUnit::Foot,
        "other" => {
            let o = obj(inner, &at)?;
            return Ok(LengthUnit::Other {
                name: req(o, "name", &at, string_of)?,
                millimetres: req(o, "millimetres", &at, f64_of)?,
            });
        }
        t => return unknown(&at, t),
    };
    alone(unit, inner, &at)
}

fn body_of(v: &Value, at: &str) -> R<Body> {
    let o = obj(v, at)?;
    let kind = req(o, "kind", at, |v, at| match v {
        Value::String(s) => match s.as_str() {
            "solid" => Ok(BodyKind::Solid),
            "sheet" => Ok(BodyKind::Sheet),
            "wire" => Ok(BodyKind::Wire),
            "general" => Ok(BodyKind::General),
            t => unknown(at, t),
        },
        _ => fail(at, ReadCause::Expected("a body kind")),
    })?;
    Ok(Body {
        id: req(o, "id", at, string_of)?,
        name: opt(o, "name", at, string_of)?,
        kind,
        regions: req(o, "regions", at, strings_of)?,
        placement: opt(o, "placement", at, placement_of)?,
    })
}

fn region_of(v: &Value, at: &str) -> R<Region> {
    let o = obj(v, at)?;
    Ok(Region {
        id: req(o, "id", at, string_of)?,
        body: req(o, "body", at, string_of)?,
        shells: req(o, "shells", at, strings_of)?,
    })
}

fn shell_of(v: &Value, at: &str) -> R<Shell> {
    let o = obj(v, at)?;
    Ok(Shell {
        id: req(o, "id", at, string_of)?,
        region: req(o, "region", at, string_of)?,
        faces: req(o, "faces", at, strings_of)?,
        wire_edges: req(o, "wire_edges", at, strings_of)?,
        free_vertices: req(o, "free_vertices", at, strings_of)?,
    })
}

fn face_of(v: &Value, at: &str) -> R<Face> {
    let o = obj(v, at)?;
    let loops = req(o, "loops", at, |v, at| {
        let (tag, inner, at) = variant_of(v, at)?;
        match tag {
            "unspecified" => Ok(FaceLoops::Unspecified(strings_of(inner, &at)?)),
            "classified" => {
                let c = obj(inner, &at)?;
                Ok(FaceLoops::Classified {
                    outer: req(c, "outer", &at, string_of)?,
                    inner: req(c, "inner", &at, strings_of)?,
                })
            }
            t => unknown(&at, t),
        }
    })?;
    Ok(Face {
        id: req(o, "id", at, string_of)?,
        shell: req(o, "shell", at, string_of)?,
        surface: req(o, "surface", at, string_of)?,
        sense: req(o, "sense", at, sense_of)?,
        loops,
        tolerance: opt(o, "tolerance", at, f64_of)?,
    })
}

fn loop_of(v: &Value, at: &str) -> R<Loop> {
    let o = obj(v, at)?;
    let boundary = req(o, "boundary", at, |v, at| {
        let (tag, inner, at) = variant_of(v, at)?;
        match tag {
            "vertex" => Ok(Boundary::Vertex(string_of(inner, &at)?)),
            "ring" => Ok(Boundary::Ring(strings_of(inner, &at)?)),
            t => unknown(&at, t),
        }
    })?;
    Ok(Loop {
        id: req(o, "id", at, string_of)?,
        face: req(o, "face", at, string_of)?,
        boundary,
    })
}

fn coedge_of(v: &Value, at: &str) -> R<Coedge> {
    let o = obj(v, at)?;
    Ok(Coedge {
        id: req(o, "id", at, string_of)?,
        owner_loop: req(o, "owner_loop", at, string_of)?,
        edge: req(o, "edge", at, string_of)?,
        sense: req(o, "sense", at, sense_of)?,
        pcurve: opt(o, "pcurve", at, pcurve_of)?,
    })
}

fn pcurve_of(v: &Value, at: &str) -> R<Pcurve> {
    let (tag, inner, at) = variant_of(v, at)?;
    let at = at.as_str();
    let i = obj(inner, at)?;
    Ok(match tag {
        "line" => Pcurve::Line {
            origin: req(i, "origin", at, fixed)?,
            direction: req(i, "direction", at, fixed)?,
        },
        "circle" => Pcurve::Circle {
            centre: req(i, "centre", at, fixed)?,
            x: req(i, "x", at, fixed)?,
            radius: req(i, "radius", at, f64_of)?,
            sense: req(i, "sense", at, sense_of)?,
        },
        "ellipse" => Pcurve::Ellipse {
            centre: req(i, "centre", at, fixed)?,
            x: req(i, "x", at, fixed)?,
            major: req(i, "major", at, f64_of)?,
            minor: req(i, "minor", at, f64_of)?,
            sense: req(i, "sense", at, sense_of)?,
        },
        "nurbs" => Pcurve::Nurbs(nurbs_pcurve_of(inner, at)?),
        "nurbs_weighted" => Pcurve::NurbsWeighted(nurbs_pcurve_of(inner, at)?),
        t => return unknown(at, t),
    })
}

fn nurbs_pcurve_of(v: &Value, at: &str) -> R<NurbsPcurve> {
    let i = obj(v, at)?;
    Ok(NurbsPcurve {
        degree: req(i, "degree", at, degree_of)?,
        knots: req(i, "knots", at, floats_of)?,
        points: req(i, "points", at, points_of::<2>)?,
        weights: opt(i, "weights", at, floats_of)?,
    })
}

fn edge_of(v: &Value, at: &str) -> R<Edge> {
    let o = obj(v, at)?;
    let carrier = req(o, "carrier", at, |v, at| {
        let (tag, inner, at) = variant_of(v, at)?;
        match tag {
            "free" => alone(EdgeCarrier::Free, inner, &at),
            "endpoints" => Ok(EdgeCarrier::Endpoints(fixed(inner, &at)?)),
            "curve" => Ok(EdgeCarrier::Curve(string_of(inner, &at)?)),
            "bounded" => {
                let b = obj(inner, &at)?;
                Ok(EdgeCarrier::Bounded {
                    curve: req(b, "curve", &at, string_of)?,
                    interval: req(b, "interval", &at, fixed)?,
                })
            }
            t => unknown(&at, t),
        }
    })?;
    Ok(Edge {
        id: req(o, "id", at, string_of)?,
        carrier,
        start: req(o, "start", at, string_of)?,
        end: req(o, "end", at, string_of)?,
        tolerance: opt(o, "tolerance", at, f64_of)?,
    })
}

fn vertex_of(v: &Value, at: &str) -> R<Vertex> {
    let o = obj(v, at)?;
    Ok(Vertex {
        id: req(o, "id", at, string_of)?,
        point: req(o, "point", at, fixed)?,
        tolerance: opt(o, "tolerance", at, f64_of)?,
    })
}

fn curve_of(v: &Value, at: &str) -> R<Curve> {
    let o = obj(v, at)?;
    Ok(Curve {
        id: req(o, "id", at, string_of)?,
        carrier: req(o, "carrier", at, curve_carrier_of)?,
    })
}

fn nurbs_curve_of(v: &Value, at: &str) -> R<NurbsCurve> {
    let i = obj(v, at)?;
    Ok(NurbsCurve {
        degree: req(i, "degree", at, degree_of)?,
        knots: req(i, "knots", at, floats_of)?,
        points: req(i, "points", at, points_of::<3>)?,
        weights: opt(i, "weights", at, floats_of)?,
        periodic: req(i, "periodic", at, bool_of)?,
    })
}

fn curve_carrier_of(v: &Value, at: &str) -> R<CurveCarrier> {
    let (tag, inner, at) = variant_of(v, at)?;
    let at = at.as_str();
    let i = obj(inner, at)?;
    Ok(match tag {
        "line" => CurveCarrier::Line {
            origin: req(i, "origin", at, fixed)?,
            direction: req(i, "direction", at, fixed)?,
        },
        "circle" => CurveCarrier::Circle {
            frame: req(i, "frame", at, frame_of)?,
            radius: req(i, "radius", at, f64_of)?,
        },
        "ellipse" => CurveCarrier::Ellipse {
            frame: req(i, "frame", at, frame_of)?,
            major: req(i, "major", at, f64_of)?,
            minor: req(i, "minor", at, f64_of)?,
        },
        "parabola" => CurveCarrier::Parabola {
            frame: req(i, "frame", at, frame_of)?,
            focal: req(i, "focal", at, f64_of)?,
        },
        "hyperbola" => CurveCarrier::Hyperbola {
            frame: req(i, "frame", at, frame_of)?,
            major: req(i, "major", at, f64_of)?,
            minor: req(i, "minor", at, f64_of)?,
        },
        "nurbs" => CurveCarrier::Nurbs(nurbs_curve_of(inner, at)?),
        "nurbs_weighted" => CurveCarrier::NurbsWeighted(nurbs_curve_of(inner, at)?),
        "form" => CurveCarrier::Form(Box::new(definition::take(inner, at)?)),
        "polyline" => CurveCarrier::Polyline {
            points: req(i, "points", at, points_of::<3>)?,
        },
        "degenerate" => CurveCarrier::Degenerate {
            point: req(i, "point", at, fixed)?,
        },
        "placed" => CurveCarrier::Placed {
            basis: req(i, "basis", at, string_of)?,
            placement: req(i, "placement", at, placement_of)?,
        },
        "other" => CurveCarrier::Other {
            kind: req(i, "kind", at, string_of)?,
        },
        t => return unknown(at, t),
    })
}

fn surface_of(v: &Value, at: &str) -> R<Surface> {
    let o = obj(v, at)?;
    Ok(Surface {
        id: req(o, "id", at, string_of)?,
        carrier: req(o, "carrier", at, surface_carrier_of)?,
    })
}

fn nurbs_surface_of(v: &Value, at: &str) -> R<NurbsSurface> {
    let i = obj(v, at)?;
    Ok(NurbsSurface {
        u_degree: req(i, "u_degree", at, degree_of)?,
        v_degree: req(i, "v_degree", at, degree_of)?,
        u_knots: req(i, "u_knots", at, floats_of)?,
        v_knots: req(i, "v_knots", at, floats_of)?,
        points: req(i, "points", at, |v, at| list_of(v, at, points_of::<3>))?,
        weights: opt(i, "weights", at, |v, at| list_of(v, at, floats_of))?,
        u_periodic: req(i, "u_periodic", at, bool_of)?,
        v_periodic: req(i, "v_periodic", at, bool_of)?,
    })
}

fn surface_carrier_of(v: &Value, at: &str) -> R<SurfaceCarrier> {
    let (tag, inner, at) = variant_of(v, at)?;
    let at = at.as_str();
    let i = obj(inner, at)?;
    Ok(match tag {
        "plane" => SurfaceCarrier::Plane {
            frame: req(i, "frame", at, frame_of)?,
        },
        "cylinder" => SurfaceCarrier::Cylinder {
            frame: req(i, "frame", at, frame_of)?,
            radius: req(i, "radius", at, f64_of)?,
        },
        "cone" => SurfaceCarrier::Cone {
            frame: req(i, "frame", at, frame_of)?,
            radius: req(i, "radius", at, f64_of)?,
            half_angle: req(i, "half_angle", at, f64_of)?,
        },
        "sphere" => SurfaceCarrier::Sphere {
            frame: req(i, "frame", at, frame_of)?,
            radius: req(i, "radius", at, f64_of)?,
        },
        "torus" => SurfaceCarrier::Torus {
            frame: req(i, "frame", at, frame_of)?,
            major: req(i, "major", at, f64_of)?,
            minor: req(i, "minor", at, f64_of)?,
        },
        "nurbs" => SurfaceCarrier::Nurbs(nurbs_surface_of(inner, at)?),
        "nurbs_weighted" => SurfaceCarrier::NurbsWeighted(nurbs_surface_of(inner, at)?),
        "defined" => SurfaceCarrier::Defined(Box::new(definition::take(inner, at)?)),
        "extrusion" => SurfaceCarrier::Extrusion {
            profile: req(i, "profile", at, string_of)?,
            vector: req(i, "vector", at, fixed)?,
        },
        "revolution" => SurfaceCarrier::Revolution {
            profile: req(i, "profile", at, string_of)?,
            origin: req(i, "origin", at, fixed)?,
            axis: req(i, "axis", at, fixed)?,
        },
        "placed" => SurfaceCarrier::Placed {
            basis: req(i, "basis", at, string_of)?,
            placement: req(i, "placement", at, placement_of)?,
        },
        "other" => SurfaceCarrier::Other {
            kind: req(i, "kind", at, string_of)?,
        },
        t => return unknown(at, t),
    })
}
