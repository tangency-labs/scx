// Written for solidcorex. Apache-2.0.
//! The DXF corpus (research 79, DX5): seeded generators of whole DXF files, each with the
//! closed-form truth of what reading it must give.
//!
//! A [`Case`] is a list of groups (a file's logical content), what a reader must return for
//! it ([`Outcome`]), and writers for the three forms the reader takes: ASCII, binary with
//! 2-byte codes and binary with 1-byte codes. The truth is in the file's own terms, in plain
//! `f64` arrays (the module depends on no geometry type): an arc is a centre, a radius and
//! two angles in degrees; a bulged polyline is vertices with bulges, whose arcs have sweep
//! `4 atan b`; an extrusion of `(0, 0, -1)` is a flag whose consequence (x negated, sense
//! reversed, elevation and thickness negated) is the checker's closed form.
//!
//! Generators first (research 79 Q11): nothing here is a downloaded file. [`corpus`] gives
//! every named case and `random` seeded ones; each generator is deterministic in its seed.
//!
//! The group-code type table of the binary writer is the reference's, restated here so that
//! the writer and the reader under test share no code.

// The variants' fields are named for what the doc of the variant says; a line each would
// only repeat it.
#![allow(missing_docs)]

use scx_base::hash::Rng;

/// A group value.
#[derive(Clone, Debug, PartialEq)]
pub enum V {
    /// Text bytes (a code page's, when not ASCII).
    T(Vec<u8>),
    /// An integer.
    I(i64),
    /// A real.
    R(f64),
}

/// A group: code and value.
pub type G = (i32, V);

/// A text group.
#[must_use]
pub fn t(code: i32, s: &str) -> G {
    (code, V::T(s.as_bytes().to_vec()))
}

/// A real group.
#[must_use]
pub fn r(code: i32, x: f64) -> G {
    (code, V::R(x))
}

/// An integer group.
#[must_use]
pub fn i(code: i32, n: i64) -> G {
    (code, V::I(n))
}

/// The groups as an ASCII file: two lines per group; reals as Rust's shortest round-trip form.
#[must_use]
pub fn ascii(groups: &[G]) -> Vec<u8> {
    let mut out = Vec::new();
    for (c, v) in groups {
        out.extend(format!("{c}\n").bytes());
        match v {
            V::T(x) => out.extend(x),
            V::I(n) => out.extend(n.to_string().bytes()),
            V::R(x) => out.extend(format!("{x:?}").bytes()),
        }
        out.push(b'\n');
    }
    out
}

/// The integer width of a code in a binary file: 16, 32, 64 bits or a one-byte flag; `None`
/// for a code of text or real type (the reference's "group code value types").
fn int_width(code: i32) -> Option<u8> {
    match code {
        60..=79 | 170..=179 | 270..=289 | 370..=389 | 400..=409 | 1060..=1070 => Some(2),
        90..=99 | 420..=429 | 440..=459 | 1071 => Some(4),
        160..=169 => Some(8),
        290..=299 => Some(1),
        _ => None,
    }
}

/// The groups as a binary file, with 2-byte group codes (`wide`, R13 and later) or 1-byte
/// codes (R12; every code in a case is below 255).
///
/// # Panics
///
/// On a code above 254 when not `wide`, or an integer outside its code's width: a generator
/// bug.
#[must_use]
#[allow(clippy::missing_panics_doc)]
pub fn binary(groups: &[G], wide: bool) -> Vec<u8> {
    let mut b = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
    for (c, v) in groups {
        if wide {
            b.extend(u16::try_from(*c).unwrap_or(0).to_le_bytes());
        } else {
            b.push(u8::try_from(*c).unwrap_or(0));
        }
        match v {
            V::T(x) => {
                b.extend(x);
                b.push(0);
            }
            V::R(x) => b.extend(x.to_le_bytes()),
            V::I(n) => match int_width(*c) {
                Some(2) => b.extend(i16::try_from(*n).unwrap_or(0).to_le_bytes()),
                Some(4) => b.extend(i32::try_from(*n).unwrap_or(0).to_le_bytes()),
                Some(8) => b.extend(n.to_le_bytes()),
                _ => b.push(u8::try_from(*n).unwrap_or(0)),
            },
        }
    }
    b
}

/// What an entity is, in the file's terms (object coordinates as written).
#[derive(Clone, Debug, PartialEq)]
pub enum Shape {
    /// `POINT`.
    Point { p: [f64; 2] },
    /// `LINE` (world coordinates).
    Line { a: [f64; 2], b: [f64; 2] },
    /// `CIRCLE`.
    Circle { c: [f64; 2], r: f64 },
    /// `ARC`, angles in degrees counter-clockwise. `exact` holds the two end points when
    /// both angles are multiples of 90 degrees: they are then `c + (+-r or 0)` exactly.
    Arc {
        c: [f64; 2],
        r: f64,
        a0: f64,
        a1: f64,
        exact: Option<([f64; 2], [f64; 2])>,
    },
    /// `LWPOLYLINE` or `POLYLINE`: vertices with the bulge leaving each. A bulge `b` is an arc
    /// of sweep `4 atan b`, counter-clockwise for `b > 0`, through the two vertices; `b == 0` a
    /// line. A closed one has the closing edge from the last vertex.
    Path {
        verts: Vec<([f64; 2], f64)>,
        closed: bool,
    },
    /// `ELLIPSE`: centre, major semi-axis vector, ratio and parameters (radians).
    Ellipse {
        c: [f64; 2],
        major: [f64; 2],
        ratio: f64,
        start: f64,
        end: f64,
    },
    /// `SPLINE` with control points, as written.
    Spline {
        degree: usize,
        knots: Vec<f64>,
        ctrl: Vec<[f64; 2]>,
        weights: Option<Vec<f64>>,
    },
    /// `SPLINE` with fit points only: the curve passes through them.
    FitSpline { fit: Vec<[f64; 2]>, degree: usize },
}

/// One entity expected.
#[derive(Clone, Debug, PartialEq)]
pub struct Expect {
    /// The entity.
    pub shape: Shape,
    /// Its layer, as written.
    pub layer: String,
    /// The elevation as written (the OCS z of a circle, arc, point or 2-D polyline; the z of a
    /// line, ellipse or spline).
    pub z: f64,
    /// The thickness as written (0 if none).
    pub thickness: f64,
    /// Whether the extrusion is `(0, 0, -1)`.
    pub down: bool,
}

/// A line of the fully expanded drawing, in world coordinates, with its elevation.
#[derive(Clone, Debug, PartialEq)]
pub struct ExpandedLine {
    /// The ends.
    pub ends: [[f64; 2]; 2],
    /// The world height.
    pub z: f64,
}

/// What reading a case must give.
#[derive(Clone, Debug, PartialEq)]
pub enum Outcome {
    /// A drawing.
    Drawing {
        /// `$INSUNITS` as written (`None`: the header does not say).
        units: Option<i64>,
        /// Entities of the `ENTITIES` section, in order.
        entities: Vec<Expect>,
        /// Records returned raw: kind and the reason's name (`NotCurve`, `OutOfPlane`,
        /// `Sloped`, `Degenerate`, `PolylineKind`, `SplineKind`).
        skipped: Vec<(String, String)>,
        /// Layer names with the string a decoder must give from the bytes: `(bytes, decoded)`.
        names: Vec<(Vec<u8>, String)>,
        /// The leaf lines of the drawing with its inserts expanded, when the case has them
        /// (otherwise `None`).
        expanded: Option<Vec<ExpandedLine>>,
        /// The `(blocks, entities after expansion)` counts, for inserts.
        counts: Option<(usize, usize)>,
    },
    /// An error whose cause the reader names: `ZeroChord`, `VertexCount`, `MissingGroup:40`,
    /// `DuplicateGroup:40`, `BadValue:40`, `MissingSeqend`, `DuplicateBlock`, `Dwg`,
    /// `Truncated`.
    Error(String),
}

/// A generated file and its truth.
#[derive(Clone, Debug, PartialEq)]
pub struct Case {
    /// A name that says what it covers.
    pub name: String,
    /// The groups of the file.
    pub groups: Vec<G>,
    /// What reading must give.
    pub outcome: Outcome,
}

impl Case {
    /// The ASCII file.
    #[must_use]
    pub fn ascii(&self) -> Vec<u8> {
        ascii(&self.groups)
    }

    /// The binary file with 2-byte codes.
    #[must_use]
    pub fn binary_wide(&self) -> Vec<u8> {
        binary(&self.groups, true)
    }

    /// The binary file with 1-byte codes.
    #[must_use]
    pub fn binary_narrow(&self) -> Vec<u8> {
        binary(&self.groups, false)
    }
}

// ---------------------------------------------------------------------------------------
// File assembly.

fn section(name: &str, body: Vec<G>) -> Vec<G> {
    let mut v = vec![t(0, "SECTION"), t(2, name)];
    v.extend(body);
    v.push(t(0, "ENDSEC"));
    v
}

/// A file of an optional header, blocks and entities.
#[must_use]
pub fn file(header: Vec<G>, blocks: Vec<G>, entities: Vec<G>) -> Vec<G> {
    let mut v = Vec::new();
    if !header.is_empty() {
        v.extend(section("HEADER", header));
    }
    if !blocks.is_empty() {
        v.extend(section("BLOCKS", blocks));
    }
    v.extend(section("ENTITIES", entities));
    v.push(t(0, "EOF"));
    v
}

/// A header of the given variables: `(name, groups)`.
fn header(vars: &[(&str, G)]) -> Vec<G> {
    vars.iter()
        .flat_map(|(n, g)| [t(9, n), g.clone()])
        .collect()
}

fn units_header(units: Option<i64>) -> Vec<G> {
    units.map_or_else(Vec::new, |u| header(&[("$INSUNITS", i(70, u))]))
}

fn ocs(down: bool) -> Vec<G> {
    if down {
        vec![r(210, 0.0), r(220, 0.0), r(230, -1.0)]
    } else {
        vec![]
    }
}

fn thick(th: f64) -> Vec<G> {
    if th == 0.0 { vec![] } else { vec![r(39, th)] }
}

/// The groups of an entity, from its truth. `handle` makes the record carry group 5 and the
/// xdata-free extras real files have.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn entity_groups(e: &Expect) -> Vec<G> {
    let mut v: Vec<G> = Vec::new();
    let head = |kind: &str| vec![t(0, kind), t(8, &e.layer)];
    match &e.shape {
        Shape::Point { p } => {
            v.extend(head("POINT"));
            v.extend([r(10, p[0]), r(20, p[1]), r(30, e.z)]);
            v.extend(thick(e.thickness));
            v.extend(ocs(e.down));
        }
        Shape::Line { a, b } => {
            v.extend(head("LINE"));
            v.extend([
                r(10, a[0]),
                r(20, a[1]),
                r(30, e.z),
                r(11, b[0]),
                r(21, b[1]),
                r(31, e.z),
            ]);
            v.extend(thick(e.thickness));
            v.extend(ocs(e.down));
        }
        Shape::Circle { c, r: rad } => {
            v.extend(head("CIRCLE"));
            v.extend([r(10, c[0]), r(20, c[1]), r(30, e.z), r(40, *rad)]);
            v.extend(thick(e.thickness));
            v.extend(ocs(e.down));
        }
        Shape::Arc {
            c, r: rad, a0, a1, ..
        } => {
            v.extend(head("ARC"));
            v.extend([
                r(10, c[0]),
                r(20, c[1]),
                r(30, e.z),
                r(40, *rad),
                r(50, *a0),
                r(51, *a1),
            ]);
            v.extend(thick(e.thickness));
            v.extend(ocs(e.down));
        }
        Shape::Path { verts, closed } => {
            // Alternate the two forms by the vertex count, so both are covered.
            if verts.len() % 2 == 0 {
                v.extend(head("LWPOLYLINE"));
                v.extend([
                    i(90, verts.len() as i64),
                    i(70, i64::from(*closed)),
                    r(38, e.z),
                ]);
                v.extend(thick(e.thickness));
                for (p, b) in verts {
                    v.extend([r(10, p[0]), r(20, p[1])]);
                    if *b != 0.0 {
                        v.push(r(42, *b));
                    }
                }
                v.extend(ocs(e.down));
            } else {
                v.extend(head("POLYLINE"));
                v.extend([
                    i(66, 1),
                    r(10, 0.0),
                    r(20, 0.0),
                    r(30, e.z),
                    i(70, i64::from(*closed)),
                ]);
                v.extend(thick(e.thickness));
                v.extend(ocs(e.down));
                for (p, b) in verts {
                    v.extend([
                        t(0, "VERTEX"),
                        t(8, &e.layer),
                        r(10, p[0]),
                        r(20, p[1]),
                        r(30, e.z),
                    ]);
                    if *b != 0.0 {
                        v.push(r(42, *b));
                    }
                }
                v.push(t(0, "SEQEND"));
            }
        }
        Shape::Ellipse {
            c,
            major,
            ratio,
            start,
            end,
        } => {
            v.extend(head("ELLIPSE"));
            v.extend([
                r(10, c[0]),
                r(20, c[1]),
                r(30, e.z),
                r(11, major[0]),
                r(21, major[1]),
                r(31, 0.0),
                r(40, *ratio),
                r(41, *start),
                r(42, *end),
            ]);
            v.extend(ocs(e.down));
        }
        Shape::Spline {
            degree,
            knots,
            ctrl,
            weights,
        } => {
            v.extend(head("SPLINE"));
            v.extend([
                i(70, if weights.is_some() { 12 } else { 8 }),
                i(71, *degree as i64),
                i(72, knots.len() as i64),
                i(73, ctrl.len() as i64),
                i(74, 0),
            ]);
            v.extend(knots.iter().map(|&k| r(40, k)));
            if let Some(w) = weights {
                v.extend(w.iter().map(|&x| r(41, x)));
            }
            for p in ctrl {
                v.extend([r(10, p[0]), r(20, p[1]), r(30, e.z)]);
            }
        }
        Shape::FitSpline { fit, degree } => {
            v.extend(head("SPLINE"));
            v.extend([
                i(70, 8),
                i(71, *degree as i64),
                i(72, 0),
                i(73, 0),
                i(74, fit.len() as i64),
            ]);
            for p in fit {
                v.extend([r(11, p[0]), r(21, p[1]), r(31, e.z)]);
            }
        }
    }
    v
}

// ---------------------------------------------------------------------------------------
// Generators.

const LAYERS: [&str; 5] = ["0", "Walls", "DIM_01", "Hidden", "a b"];
const TAU: f64 = core::f64::consts::TAU;

/// A number with few bits (a multiple of 1/64 in `[-range, range)`), so that arithmetic on it
/// is often exact.
fn dyadic(rng: &mut Rng, range: f64) -> f64 {
    (rng.next_signed_unit() * range * 64.0).round() / 64.0
}

fn pick<T: Copy + Default>(rng: &mut Rng, xs: &[T]) -> T {
    let n = rng.next_u64() % (xs.len().max(1) as u64);
    xs.get(n as usize).copied().unwrap_or_default()
}

fn coin(rng: &mut Rng) -> bool {
    rng.next_u64() & 1 == 1
}

fn common(rng: &mut Rng, shape: impl FnOnce(&mut Rng) -> Shape, ocs_ok: bool) -> Expect {
    let shape = shape(rng);
    let z = if coin(rng) { dyadic(rng, 10.0) } else { 0.0 };
    // Ellipses and splines have no thickness group.
    let has_thickness = !matches!(
        shape,
        Shape::Ellipse { .. } | Shape::Spline { .. } | Shape::FitSpline { .. }
    );
    let thickness = if coin(rng) && has_thickness {
        dyadic(rng, 5.0)
    } else {
        0.0
    };
    Expect {
        shape,
        layer: pick(rng, &LAYERS).to_string(),
        z,
        thickness,
        down: ocs_ok && coin(rng),
    }
}

/// A random entity of kind `kind` (0 to 9), valid by construction.
#[must_use]
#[allow(clippy::missing_panics_doc)]
pub fn entity(rng: &mut Rng, kind: usize) -> Expect {
    let p = |rng: &mut Rng| [dyadic(rng, 100.0), dyadic(rng, 100.0)];
    match kind % 10 {
        0 => common(rng, |rng| Shape::Point { p: p(rng) }, true),
        1 => {
            let (a, mut b) = (p(rng), p(rng));
            if a == b {
                b[0] += 1.0;
            }
            // A line is a WCS entity: its two heights are equal and it has no OCS mirror.
            common(rng, |_| Shape::Line { a, b }, false)
        }
        2 => common(
            rng,
            |rng| Shape::Circle {
                c: p(rng),
                r: 0.25 + dyadic(rng, 20.0).abs(),
            },
            true,
        ),
        3 => {
            let q = rng.next_u64().is_multiple_of(5);
            let (a0, a1) = if q {
                let k = (rng.next_u64() % 4) as f64 * 90.0;
                let n = 1.0 + (rng.next_u64() % 3) as f64;
                (k, k + 90.0 * n)
            } else {
                let a0 = dyadic(rng, 360.0);
                (a0, a0 + 1.0 + dyadic(rng, 170.0).abs())
            };
            let c = p(rng);
            let rad = 0.5 + dyadic(rng, 30.0).abs();
            let exact = (a0 % 90.0 == 0.0 && a1 % 90.0 == 0.0).then(|| {
                let at = |a: f64| {
                    let (dx, dy) = match (a / 90.0).rem_euclid(4.0) as u8 {
                        0 => (rad, 0.0),
                        1 => (0.0, rad),
                        2 => (-rad, 0.0),
                        _ => (0.0, -rad),
                    };
                    [c[0] + dx, c[1] + dy]
                };
                (at(a0), at(a1))
            });
            common(
                rng,
                |_| Shape::Arc {
                    c,
                    r: rad,
                    a0,
                    a1,
                    exact,
                },
                true,
            )
        }
        4 | 5 => {
            let n = 2 + (rng.next_u64() % 6) as usize;
            let mut verts = Vec::new();
            let mut cur = p(rng);
            for _ in 0..n {
                let b = match rng.next_u64() % 4 {
                    0 => 0.0,
                    1 => dyadic(rng, 1.0),
                    2 => dyadic(rng, 8.0),
                    _ => pick(rng, &[1.0, -1.0, 0.5, -0.5, 2.0, 100.0]),
                };
                verts.push((cur, b));
                // The next vertex is distinct (a bulge on a zero chord is refused).
                cur = [
                    cur[0] + 0.5 + dyadic(rng, 20.0).abs(),
                    cur[1] + dyadic(rng, 20.0),
                ];
            }
            let closed = coin(rng) && n > 2;
            common(rng, |_| Shape::Path { verts, closed }, true)
        }
        6 => {
            let a = 0.5 + dyadic(rng, 10.0).abs();
            let ang = dyadic(rng, 3.0);
            let (s, c) = scx_num::fmath::sin_cos(ang);
            let (full, start) = (rng.next_u64().is_multiple_of(3), dyadic(rng, 3.0));
            let (start, end) = if full {
                (0.0, TAU)
            } else {
                (start, start + 0.25 + dyadic(rng, 2.5).abs())
            };
            common(
                rng,
                |rng| Shape::Ellipse {
                    c: p(rng),
                    major: [a * c, a * s],
                    ratio: 0.125 + (rng.next_u64() % 7) as f64 / 8.0,
                    start,
                    end,
                },
                true,
            )
        }
        7 => {
            // A clamped quadratic Bezier or cubic with dyadic control points.
            let degree = 2 + (rng.next_u64() % 2) as usize;
            let mut knots = vec![0.0; degree + 1];
            knots.extend(vec![1.0; degree + 1]);
            let ctrl: Vec<[f64; 2]> = (0..=degree).map(|_| p(rng)).collect();
            let weights = coin(rng).then(|| {
                (0..=degree)
                    .map(|_| 0.5 + (rng.next_u64() % 4) as f64 * 0.25)
                    .collect()
            });
            common(
                rng,
                |_| Shape::Spline {
                    degree,
                    knots,
                    ctrl,
                    weights,
                },
                false,
            )
        }
        8 => {
            let n = 4 + (rng.next_u64() % 5) as usize;
            let mut x = dyadic(rng, 10.0);
            let fit = (0..n)
                .map(|_| {
                    x += 1.0 + dyadic(rng, 3.0).abs();
                    [x, dyadic(rng, 10.0)]
                })
                .collect();
            common(rng, |_| Shape::FitSpline { fit, degree: 3 }, false)
        }
        _ => common(rng, |rng| Shape::Point { p: p(rng) }, true),
    }
}

fn drawing_case(name: &str, units: Option<i64>, ents: Vec<Expect>) -> Case {
    let body: Vec<G> = ents.iter().flat_map(entity_groups).collect();
    Case {
        name: name.to_string(),
        groups: file(units_header(units), vec![], body),
        outcome: Outcome::Drawing {
            units,
            entities: ents,
            skipped: vec![],
            names: vec![],
            expanded: None,
            counts: None,
        },
    }
}

/// Every `$INSUNITS` code of the reference's table, a code outside it, and none given.
#[must_use]
pub fn units_cases() -> Vec<Case> {
    let line = Expect {
        shape: Shape::Line {
            a: [0.0, 0.0],
            b: [1.0, 0.0],
        },
        layer: "0".into(),
        z: 0.0,
        thickness: 0.0,
        down: false,
    };
    let mut v: Vec<Case> = (0..=24)
        .chain([25, 99, -1])
        .map(|u| drawing_case(&format!("units {u}"), Some(u), vec![line.clone()]))
        .collect();
    v.push(drawing_case("units absent", None, vec![line]));
    v
}

/// One drawing per entity kind and extrusion, seeded.
#[must_use]
pub fn entity_cases(seed: u64) -> Vec<Case> {
    let mut rng = Rng::new(seed);
    let mut v = Vec::new();
    for kind in 0..9 {
        for k in 0..6 {
            let mut e = entity(&mut rng, kind);
            // Cover each extrusion, elevation and thickness for every kind.
            if matches!(
                e.shape,
                Shape::Line { .. } | Shape::Spline { .. } | Shape::FitSpline { .. }
            ) {
                e.down = false;
            } else {
                e.down = k % 2 == 1;
            }
            e.z = [0.0, 3.5, -2.25, 1e3].get(k % 4).copied().unwrap_or(0.0);
            e.thickness = [0.0, 0.5, 2.0].get(k % 3).copied().unwrap_or(0.0);
            if matches!(
                e.shape,
                Shape::Ellipse { .. } | Shape::Spline { .. } | Shape::FitSpline { .. }
            ) {
                e.thickness = 0.0;
            }
            v.push(drawing_case(&format!("kind {kind} #{k}"), Some(4), vec![e]));
        }
    }
    v
}

/// Bulged polylines over many chords and bulges, `|b| > 1` and `b = +-1` among them, both
/// polyline forms, open and closed, both extrusions.
#[must_use]
pub fn bulge_cases(seed: u64) -> Vec<Case> {
    let mut rng = Rng::new(seed);
    let bulges = [
        0.0, 1e-3, 0.25, 0.5, 1.0, 1.5, 3.0, 10.0, 100.0, 1e4, -0.5, -1.0, -2.0, -30.0,
    ];
    let mut v = Vec::new();
    for (k, &b) in bulges.iter().enumerate() {
        for n in [2usize, 3, 4] {
            let mut verts = Vec::new();
            let mut cur = [dyadic(&mut rng, 50.0), dyadic(&mut rng, 50.0)];
            for j in 0..n {
                verts.push((cur, if j % 2 == 0 { b } else { -b * 0.5 }));
                cur = [
                    cur[0] + 1.0 + dyadic(&mut rng, 10.0).abs(),
                    cur[1] + dyadic(&mut rng, 10.0),
                ];
            }
            let e = Expect {
                shape: Shape::Path {
                    verts,
                    closed: n > 2 && k % 2 == 0,
                },
                layer: "0".into(),
                z: 0.0,
                thickness: 0.0,
                down: k % 3 == 0,
            };
            v.push(drawing_case(&format!("bulge {b} n{n}"), None, vec![e]));
        }
    }
    v
}

/// Names in code pages: the bytes and what a decoder must give.
#[must_use]
pub fn code_page_cases() -> Vec<Case> {
    let line = |layer: &[u8]| {
        vec![
            t(0, "LINE"),
            (8, V::T(layer.to_vec())),
            r(10, 0.0),
            r(20, 0.0),
            r(30, 0.0),
            r(11, 1.0),
            r(21, 0.0),
            r(31, 0.0),
        ]
    };
    // (version, code page, name bytes, decoded)
    let cases: [(&str, Option<&str>, &[u8], &str); 8] = [
        ("AC1015", Some("ANSI_1252"), b"Fa\xE7ade", "Façade"),
        ("AC1015", Some("ANSI_1252"), b"\x80 \x99 \x9F", "€ ™ Ÿ"),
        ("AC1015", Some("ISO8859-1"), b"\xFCber", "über"),
        ("AC1015", Some("ASCII"), b"plain", "plain"),
        ("AC1015", None, b"plain", "plain"),
        ("AC1021", Some("ANSI_1252"), "Façade".as_bytes(), "Façade"),
        ("AC1027", Some("UTF-8"), "Δ-ø".as_bytes(), "Δ-ø"),
        ("AC1015", Some("ANSI_1252"), b"A\\U+00E9B", "AéB"),
    ];
    cases
        .iter()
        .enumerate()
        .map(|(k, (ver, cp, bytes, decoded))| {
            let mut h = vec![t(9, "$ACADVER"), t(1, ver)];
            if let Some(cp) = cp {
                h.extend([t(9, "$DWGCODEPAGE"), t(3, cp)]);
            }
            let layer = (*decoded).to_string();
            let _ = &layer;
            Case {
                name: format!("code page {k}: {ver} {cp:?}"),
                groups: file(h, vec![], line(bytes)),
                outcome: Outcome::Drawing {
                    units: None,
                    entities: vec![],
                    skipped: vec![],
                    names: vec![(bytes.to_vec(), (*decoded).to_string())],
                    expanded: None,
                    counts: None,
                },
            }
        })
        .collect()
}

/// A world point under scale `s`, quarter turns `q` and translation, in the order the format
/// gives: scale, rotate, translate (exact on dyadic scales and quarter turns).
fn place(p: [f64; 2], s: f64, q: u32, at: [f64; 2]) -> [f64; 2] {
    let (x, y) = (p[0] * s, p[1] * s);
    let (x, y) = match q % 4 {
        0 => (x, y),
        1 => (-y, x),
        2 => (-x, -y),
        _ => (y, -x),
    };
    [x + at[0], y + at[1]]
}

/// Chains of nested inserts of `depth` levels, quarter turns and dyadic scales (exact), the
/// leaf's expanded line in closed form; and arrays.
#[must_use]
pub fn nesting_cases(seed: u64) -> Vec<Case> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    let block = |name: &str, body: Vec<G>| {
        let mut v = vec![
            t(0, "BLOCK"),
            t(8, "0"),
            t(2, name),
            i(70, 0),
            r(10, 0.0),
            r(20, 0.0),
            r(30, 0.0),
            t(3, name),
        ];
        v.extend(body);
        v.push(t(0, "ENDBLK"));
        v
    };
    let insert =
        |name: &str, at: [f64; 2], s: f64, q: u32, cols: i64, rows: i64, dx: f64, dy: f64| {
            let mut v = vec![
                t(0, "INSERT"),
                t(8, "0"),
                t(2, name),
                r(10, at[0]),
                r(20, at[1]),
                r(30, 0.0),
                r(41, s),
                r(42, s),
                r(43, 1.0),
                r(50, 90.0 * f64::from(q)),
            ];
            if cols > 1 || rows > 1 {
                v.extend([i(70, cols), i(71, rows), r(44, dx), r(45, dy)]);
            }
            v
        };
    for depth in [1usize, 2, 3, 5, 8, 16, 40] {
        let leaf = [[1.0, 0.0], [3.0, 1.0]];
        let mut blocks = block("L0", {
            let e = Expect {
                shape: Shape::Line {
                    a: leaf[0],
                    b: leaf[1],
                },
                layer: "0".into(),
                z: 0.0,
                thickness: 0.0,
                down: false,
            };
            entity_groups(&e)
        });
        let mut levels = Vec::new();
        for d in 1..=depth {
            let s = pick(&mut rng, &[0.5, 1.0, 2.0]);
            let q = (rng.next_u64() % 4) as u32;
            let at = [dyadic(&mut rng, 8.0), dyadic(&mut rng, 8.0)];
            levels.push((s, q, at));
            blocks.extend(block(
                &format!("L{d}"),
                insert(&format!("L{}", d - 1), at, s, q, 1, 1, 0.0, 0.0),
            ));
        }
        // The model inserts the top block once, at the origin.
        let top = insert(&format!("L{depth}"), [0.0, 0.0], 1.0, 0, 1, 1, 0.0, 0.0);
        let ends = leaf.map(|mut p| {
            for &(s, q, at) in &levels {
                p = place(p, s, q, at);
            }
            p
        });
        out.push(Case {
            name: format!("nesting depth {depth}"),
            groups: file(vec![], blocks, top),
            outcome: Outcome::Drawing {
                units: None,
                entities: vec![],
                skipped: vec![],
                names: vec![],
                expanded: Some(vec![ExpandedLine { ends, z: 0.0 }]),
                counts: Some((depth + 1, 1)),
            },
        });
    }
    // Arrays: 3 x 2 cells, rotated by a quarter turn, spacing along the rotated axes.
    for q in 0..4u32 {
        let leaf = [[0.0, 0.0], [1.0, 0.0]];
        let blocks = block(
            "B",
            entity_groups(&Expect {
                shape: Shape::Line {
                    a: leaf[0],
                    b: leaf[1],
                },
                layer: "0".into(),
                z: 0.0,
                thickness: 0.0,
                down: false,
            }),
        );
        let (dx, dy) = (4.0, 8.0);
        let model = insert("B", [10.0, 20.0], 2.0, q, 3, 2, dx, dy);
        let mut lines = Vec::new();
        for row in 0..2 {
            for col in 0..3 {
                // The cell offset is along the rotated axes and not scaled.
                let off = place(
                    [f64::from(col) * dx, f64::from(row) * dy],
                    1.0,
                    q,
                    [0.0, 0.0],
                );
                let ends = leaf.map(|p| place(p, 2.0, q, [10.0 + off[0], 20.0 + off[1]]));
                lines.push(ExpandedLine { ends, z: 0.0 });
            }
        }
        out.push(Case {
            name: format!("array 3x2 quarter turns {q}"),
            groups: file(vec![], blocks, model),
            outcome: Outcome::Drawing {
                units: None,
                entities: vec![],
                skipped: vec![],
                names: vec![],
                expanded: Some(lines),
                counts: Some((1, 6)),
            },
        });
    }
    out
}

/// An `ARC` from 30 to 390 degrees, a whole turn as written, is its circle, seen from either side.
#[must_use]
pub fn whole_turn_cases() -> Vec<Case> {
    [(1.0, false), (-1.0, true)]
        .map(|(normal, down)| Case {
            name: format!("whole-turn arc, extrusion {normal}"),
            groups: file(
                vec![],
                vec![],
                vec![
                    t(0, "ARC"),
                    t(8, "0"),
                    r(10, 4.0),
                    r(20, 2.0),
                    r(30, 0.0),
                    r(40, 1.5),
                    r(50, 30.0),
                    r(51, 390.0),
                    r(210, 0.0),
                    r(220, 0.0),
                    r(230, normal),
                ],
            ),
            outcome: Outcome::Drawing {
                units: None,
                entities: vec![Expect {
                    shape: Shape::Circle {
                        c: [4.0, 2.0],
                        r: 1.5,
                    },
                    layer: "0".into(),
                    z: 0.0,
                    thickness: 0.0,
                    down,
                }],
                skipped: vec![],
                names: vec![],
                expanded: None,
                counts: None,
            },
        })
        .to_vec()
}

/// Records a reader returns raw, with the reason's name.
#[must_use]
pub fn skipped_cases() -> Vec<Case> {
    let mk = |name: &str, g: Vec<G>, kind: &str, reason: &str| Case {
        name: name.to_string(),
        groups: file(vec![], vec![], g),
        outcome: Outcome::Drawing {
            units: None,
            entities: vec![],
            skipped: vec![(kind.to_string(), reason.to_string())],
            names: vec![],
            expanded: None,
            counts: None,
        },
    };
    vec![
        mk(
            "text",
            vec![
                t(0, "TEXT"),
                r(10, 0.0),
                r(20, 0.0),
                r(40, 2.5),
                t(1, "hello"),
            ],
            "TEXT",
            "NotCurve",
        ),
        mk(
            "hatch",
            vec![t(0, "HATCH"), t(2, "SOLID"), i(70, 1)],
            "HATCH",
            "NotCurve",
        ),
        mk(
            "tilted circle",
            vec![
                t(0, "CIRCLE"),
                r(10, 0.0),
                r(20, 0.0),
                r(40, 1.0),
                r(210, 1.0),
                r(220, 0.0),
                r(230, 0.0),
            ],
            "CIRCLE",
            "OutOfPlane",
        ),
        mk(
            "sloped line",
            vec![
                t(0, "LINE"),
                r(10, 0.0),
                r(20, 0.0),
                r(30, 0.0),
                r(11, 1.0),
                r(21, 1.0),
                r(31, 2.0),
            ],
            "LINE",
            "Sloped",
        ),
        mk(
            "one vertex",
            vec![
                t(0, "LWPOLYLINE"),
                i(90, 1),
                i(70, 0),
                r(10, 1.0),
                r(20, 1.0),
            ],
            "LWPOLYLINE",
            "Degenerate",
        ),
        mk(
            // 1.7e-9 long where an `f64` steps by 1.2e-7: its ends are one point.
            "arc shorter than its place can hold",
            vec![
                t(0, "ARC"),
                r(10, 1e9),
                r(20, 1e9),
                r(40, 1.0),
                r(50, 30.0),
                r(51, 30.000_000_1),
            ],
            "ARC",
            "Degenerate",
        ),
        mk(
            "polygon mesh",
            vec![
                t(0, "POLYLINE"),
                i(66, 1),
                i(70, 16),
                t(0, "VERTEX"),
                r(10, 0.0),
                r(20, 0.0),
                t(0, "SEQEND"),
            ],
            "POLYLINE",
            "PolylineKind",
        ),
        mk(
            "periodic spline",
            vec![
                t(0, "SPLINE"),
                i(70, 2),
                i(71, 2),
                i(72, 6),
                i(73, 3),
                r(40, 0.0),
                r(40, 0.0),
                r(40, 0.0),
                r(40, 1.0),
                r(40, 1.0),
                r(40, 1.0),
                r(10, 0.0),
                r(20, 0.0),
                r(10, 1.0),
                r(20, 1.0),
                r(10, 2.0),
                r(20, 0.0),
            ],
            "SPLINE",
            "SplineKind",
        ),
    ]
}

/// Files a reader must refuse, with the cause's name.
#[must_use]
pub fn hostile_cases() -> Vec<Case> {
    let mk = |name: &str, g: Vec<G>, cause: &str| Case {
        name: name.to_string(),
        groups: file(vec![], vec![], g),
        outcome: Outcome::Error(cause.to_string()),
    };
    let lw = |vs: &[(f64, f64, f64)], declared: i64| {
        let mut v = vec![t(0, "LWPOLYLINE"), i(90, declared), i(70, 0)];
        for &(x, y, b) in vs {
            v.extend([r(10, x), r(20, y)]);
            if b != 0.0 {
                v.push(r(42, b));
            }
        }
        v
    };
    let mut out = vec![
        mk(
            "bulge on a zero chord",
            lw(&[(1.0, 1.0, 0.5), (1.0, 1.0, 0.0)], 2),
            "ZeroChord",
        ),
        mk(
            "vertex count",
            lw(&[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], 3),
            "VertexCount",
        ),
        mk(
            "circle without radius",
            vec![t(0, "CIRCLE"), r(10, 0.0), r(20, 0.0)],
            "MissingGroup:40",
        ),
        mk(
            "circle of radius zero",
            vec![t(0, "CIRCLE"), r(10, 0.0), r(20, 0.0), r(40, 0.0)],
            "BadValue:40",
        ),
        mk(
            "circle of negative radius",
            vec![t(0, "CIRCLE"), r(10, 0.0), r(20, 0.0), r(40, -2.0)],
            "BadValue:40",
        ),
        mk(
            "radius twice",
            vec![
                t(0, "CIRCLE"),
                r(10, 0.0),
                r(20, 0.0),
                r(40, 1.0),
                r(40, 2.0),
            ],
            "DuplicateGroup:40",
        ),
        mk(
            "polyline without SEQEND",
            vec![
                t(0, "POLYLINE"),
                i(66, 1),
                t(0, "VERTEX"),
                r(10, 0.0),
                r(20, 0.0),
            ],
            "MissingSeqend",
        ),
        mk(
            "insert of scale zero",
            vec![
                t(0, "INSERT"),
                t(2, "B"),
                r(10, 0.0),
                r(20, 0.0),
                r(41, 0.0),
            ],
            "BadValue:41",
        ),
    ];
    let b = |n: &str| vec![t(0, "BLOCK"), t(2, n), t(0, "ENDBLK")];
    let mut dup = b("B");
    dup.extend(b("b"));
    out.push(Case {
        name: "duplicate block (case-insensitive)".into(),
        groups: file(vec![], dup, vec![]),
        outcome: Outcome::Error("DuplicateBlock".into()),
    });
    out
}

/// A drawing of `n` random entities of every kind, in one file.
#[must_use]
pub fn random(seed: u64, n: usize) -> Case {
    let mut rng = Rng::new(seed);
    let ents: Vec<Expect> = (0..n).map(|k| entity(&mut rng, k)).collect();
    drawing_case(
        &format!("random {seed} x{n}"),
        Some(1 + (seed % 24) as i64),
        ents,
    )
}

/// The whole corpus: every named case and `randoms` seeded drawings of `per` entities.
#[must_use]
pub fn corpus(seed: u64, randoms: usize, per: usize) -> Vec<Case> {
    let mut v = units_cases();
    v.extend(entity_cases(seed));
    v.extend(bulge_cases(seed ^ 0xB));
    v.extend(code_page_cases());
    v.extend(nesting_cases(seed ^ 0x2));
    v.extend(whole_turn_cases());
    v.extend(skipped_cases());
    v.extend(hostile_cases());
    v.extend((0..randoms).map(|k| random(seed.wrapping_add(k as u64), per)));
    v
}

/// A large ASCII drawing for timing: `n` random entities.
#[must_use]
pub fn large(seed: u64, n: usize) -> Vec<G> {
    random(seed, n).groups
}

// ---------------------------------------------------------------------------------------
// The file model: the structure a file needs to open in AutoCAD without repair (DX10).

/// The structure of a complete file of a version, as data: what the format reference lists
/// for a minimal drawing that `AutoCAD` opens without repair.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FileStructure {
    /// `$ACADVER`.
    pub version: &'static str,
    /// The sections, in order.
    pub sections: &'static [&'static str],
    /// The tables in order, with the record names each must hold (compared without case).
    pub tables: &'static [(&'static str, &'static [&'static str])],
    /// The blocks `BLOCKS` must hold, each with a `BLOCK` and an `ENDBLK`.
    pub blocks: &'static [&'static str],
    /// The classes `CLASSES` must declare (the object types `OBJECTS` holds that are not built
    /// in).
    pub classes: &'static [&'static str],
    /// The names the root dictionary must hold, each pointing at a dictionary.
    pub root_keys: &'static [&'static str],
    /// The layouts `ACAD_LAYOUT` must hold, each a `LAYOUT` owned by that dictionary whose
    /// block record points back at it.
    pub layouts: &'static [&'static str],
    /// Whether every object has a handle (group 5, or 105 for a dimension style) that is
    /// unique, an owner (330) that resolves, and every hard pointer (340, 350) resolving.
    pub handles: bool,
}

/// R2000 (`AC1015`): the nine tables, the two blocks, the objects.
pub const R2000_STRUCTURE: FileStructure = FileStructure {
    version: "AC1015",
    sections: &[
        "HEADER", "CLASSES", "TABLES", "BLOCKS", "ENTITIES", "OBJECTS",
    ],
    tables: &[
        ("VPORT", &["*Active"]),
        ("LTYPE", &["ByBlock", "ByLayer", "Continuous"]),
        ("LAYER", &["0"]),
        ("STYLE", &["Standard"]),
        ("VIEW", &[]),
        ("UCS", &[]),
        ("APPID", &["ACAD"]),
        ("DIMSTYLE", &["Standard"]),
        ("BLOCK_RECORD", &["*Model_Space", "*Paper_Space"]),
    ],
    blocks: &["*Model_Space", "*Paper_Space"],
    classes: &["ACDBDICTIONARYWDFLT", "ACDBPLACEHOLDER", "LAYOUT"],
    root_keys: &["ACAD_GROUP", "ACAD_LAYOUT", "ACAD_PLOTSTYLENAME"],
    layouts: &["Model", "Layout1"],
    handles: true,
};

/// R12 (`AC1009`): the header, the three tables an entity names, the entities; no handles.
pub const R12_STRUCTURE: FileStructure = FileStructure {
    version: "AC1009",
    sections: &["HEADER", "TABLES", "ENTITIES"],
    tables: &[
        ("LTYPE", &["CONTINUOUS"]),
        ("LAYER", &["0"]),
        ("STYLE", &["STANDARD"]),
    ],
    blocks: &[],
    classes: &[],
    root_keys: &[],
    layouts: &[],
    handles: false,
};

/// The `(code, value)` pairs of an ASCII file, values trimmed of the line end.
#[must_use]
pub fn pairs(text: &str) -> Vec<(i32, String)> {
    let mut lines = text.lines();
    let mut out = Vec::new();
    while let (Some(c), Some(v)) = (lines.next(), lines.next()) {
        if let Ok(c) = c.trim().parse::<i32>() {
            out.push((c, v.trim_end().to_string()));
        }
    }
    out
}

/// The text of the first group `code` after the group `(9, var)`.
fn header_var<'a>(p: &'a [(i32, String)], var: &str, code: i32) -> Option<&'a str> {
    let at = p.iter().position(|(c, v)| *c == 9 && v == var)?;
    p.get(at + 1..)?
        .iter()
        .take_while(|(c, _)| *c != 9 && *c != 0)
        .find(|(c, _)| *c == code)
        .map(|(_, v)| v.as_str())
}

/// Checks `text` against the structure `s`: `layers` are the layer names entities use and
/// `insunits` the `$INSUNITS` it must say. `Err` names the first failure.
///
/// # Errors
///
/// A string naming what is missing, out of order, duplicated or dangling.
// A checker of a generated file: it indexes the pairs it has just counted.
#[allow(
    clippy::too_many_lines,
    clippy::missing_panics_doc,
    clippy::indexing_slicing
)]
pub fn check_structure(
    text: &str,
    s: &FileStructure,
    layers: &[&str],
    insunits: i64,
) -> Result<(), String> {
    let p = pairs(text);
    // Sections, in order.
    let mut names = Vec::new();
    for w in p.windows(2) {
        if w[0] == (0, "SECTION".to_string()) && w[1].0 == 2 {
            names.push(w[1].1.clone());
        }
    }
    if names != s.sections {
        return Err(format!("sections {names:?}, wanted {:?}", s.sections));
    }
    if p.last() != Some(&(0, "EOF".to_string())) {
        return Err("no EOF last".into());
    }
    let opens = p
        .iter()
        .filter(|x| **x == (0, "SECTION".to_string()))
        .count();
    let closes = p
        .iter()
        .filter(|x| **x == (0, "ENDSEC".to_string()))
        .count();
    if opens != closes {
        return Err(format!("{opens} SECTION, {closes} ENDSEC"));
    }
    if header_var(&p, "$ACADVER", 1) != Some(s.version) {
        return Err("$ACADVER".into());
    }
    if header_var(&p, "$INSUNITS", 70) != Some(insunits.to_string().as_str()) {
        return Err(format!(
            "$INSUNITS {:?}, wanted {insunits}",
            header_var(&p, "$INSUNITS", 70)
        ));
    }
    for class in s.classes {
        if !p
            .windows(2)
            .any(|w| w[0] == (0, "CLASS".to_string()) && w[1] == (1, (*class).to_string()))
        {
            return Err(format!("no class {class}"));
        }
    }
    // Tables: order, counts, records.
    let mut at = 0;
    let mut table_names = Vec::new();
    let mut records: Vec<(String, Vec<String>, i64)> = Vec::new();
    while at < p.len() {
        if p[at] == (0, "TABLE".to_string()) {
            let name = p
                .get(at + 1)
                .filter(|x| x.0 == 2)
                .map(|x| x.1.clone())
                .ok_or("TABLE without a name")?;
            let end = p[at..]
                .iter()
                .position(|x| *x == (0, "ENDTAB".to_string()))
                .ok_or("TABLE without ENDTAB")?
                + at;
            let body = &p[at + 2..end];
            let declared = body
                .iter()
                .find(|x| x.0 == 70)
                .map(|x| x.1.parse::<i64>().unwrap_or(-1))
                .ok_or("table without a count")?;
            let kind = name.clone();
            let recs: Vec<String> = body
                .iter()
                .enumerate()
                .filter(|(_, x)| x.0 == 0 && x.1 == kind)
                .filter_map(|(k, _)| body[k + 1..].iter().find(|x| x.0 == 2).map(|x| x.1.clone()))
                .collect();
            table_names.push(name.clone());
            records.push((name, recs, declared));
            at = end;
        }
        at += 1;
    }
    let want: Vec<&str> = s.tables.iter().map(|t| t.0).collect();
    if table_names != want {
        return Err(format!("tables {table_names:?}, wanted {want:?}"));
    }
    for ((name, recs, declared), (_, required)) in records.iter().zip(s.tables) {
        if i64::try_from(recs.len()).ok() != Some(*declared) {
            return Err(format!(
                "table {name}: count {declared}, {} records",
                recs.len()
            ));
        }
        for r in *required {
            if !recs.iter().any(|x| x.eq_ignore_ascii_case(r)) {
                return Err(format!("table {name}: no record {r}"));
            }
        }
        if name == "LAYER" {
            for l in layers {
                if !recs.iter().any(|x| x.eq_ignore_ascii_case(l)) {
                    return Err(format!("no layer {l}"));
                }
            }
        }
    }
    // Blocks.
    for b in s.blocks {
        let named = p
            .windows(2)
            .any(|w| w[0] == (100, "AcDbBlockBegin".to_string()) && w[1] == (2, (*b).to_string()));
        if !named {
            return Err(format!("no block {b}"));
        }
    }
    let nb = p.iter().filter(|x| **x == (0, "BLOCK".to_string())).count();
    let ne = p
        .iter()
        .filter(|x| **x == (0, "ENDBLK".to_string()))
        .count();
    if nb != s.blocks.len() || ne != nb {
        return Err(format!("{nb} BLOCK, {ne} ENDBLK"));
    }
    // Entities name layers that exist.
    let ent_start = p
        .windows(2)
        .position(|w| w[0] == (0, "SECTION".to_string()) && w[1] == (2, "ENTITIES".to_string()))
        .ok_or("no ENTITIES")?;
    let ent_end = p[ent_start..]
        .iter()
        .position(|x| *x == (0, "ENDSEC".to_string()))
        .ok_or("ENTITIES not closed")?
        + ent_start;
    let ents = &p[ent_start + 2..ent_end];
    let layer_table: Vec<&String> = records
        .iter()
        .filter(|r| r.0 == "LAYER")
        .flat_map(|r| &r.1)
        .collect();
    for (c, v) in ents {
        if *c == 8 && !layer_table.iter().any(|l| l.eq_ignore_ascii_case(v)) {
            return Err(format!("an entity on layer {v}, not in the table"));
        }
    }
    if !s.handles {
        if p.iter().any(|(c, _)| *c == 5 || *c == 330) {
            return Err("R12 has no handles".into());
        }
        return Ok(());
    }
    // Handles: unique, resolving.
    let mut handles = std::collections::BTreeSet::new();
    let mut max = 0u64;
    // (The header's `$HANDSEED` is group 5 too: it is not a handle.)
    let after_header = p
        .iter()
        .position(|x| *x == (0, "ENDSEC".to_string()))
        .unwrap_or(0);
    for (c, v) in &p[after_header..] {
        if *c == 5 || *c == 105 {
            let h = u64::from_str_radix(v, 16).map_err(|_| format!("handle {v}"))?;
            if !handles.insert(h) {
                return Err(format!("handle {v} twice"));
            }
            max = max.max(h);
        }
    }
    let seed = header_var(&p, "$HANDSEED", 5)
        .and_then(|v| u64::from_str_radix(v, 16).ok())
        .ok_or("$HANDSEED")?;
    if seed <= max {
        return Err(format!("$HANDSEED {seed:X} not above {max:X}"));
    }
    for (c, v) in &p {
        if matches!(*c, 330 | 340 | 350 | 390) && v != "0" {
            let h = u64::from_str_radix(v, 16).map_err(|_| format!("pointer {v}"))?;
            if !handles.contains(&h) {
                return Err(format!("pointer {v} resolves to nothing"));
            }
        }
    }
    // Entities are owned by the model-space block record.
    let model_record = {
        let k = p
            .windows(2)
            .position(|w| {
                w[0].0 == 100
                    && w[0].1 == "AcDbBlockTableRecord"
                    && w[1] == (2, "*Model_Space".to_string())
            })
            .ok_or("no model block record")?;
        let h = p[..k]
            .iter()
            .rev()
            .find(|x| x.0 == 5)
            .ok_or("block record handle")?;
        h.1.clone()
    };
    let mut k = 0;
    while k < ents.len() {
        if ents[k].0 == 0 && ents[k].1 != "VERTEX" && ents[k].1 != "SEQEND" {
            let owner = ents[k + 1..]
                .iter()
                .take_while(|x| x.0 != 0)
                .find(|x| x.0 == 330);
            if owner.map(|x| &x.1) != Some(&model_record) {
                return Err(format!("entity {} not owned by the model space", ents[k].1));
            }
        }
        k += 1;
    }
    // The root dictionary and the layouts.
    let obj = p
        .windows(2)
        .position(|w| w[0] == (0, "SECTION".to_string()) && w[1] == (2, "OBJECTS".to_string()))
        .ok_or("no OBJECTS")?;
    let objs = &p[obj..];
    let dict = |h: &str| -> Option<Vec<(String, String)>> {
        let k = objs.iter().position(|x| x.0 == 5 && x.1 == h)?;
        let kind = &objs.get(k.checked_sub(1)?)?.1;
        if kind != "DICTIONARY" && kind != "ACDBDICTIONARYWDFLT" {
            return None;
        }
        let end = objs[k + 1..]
            .iter()
            .position(|x| x.0 == 0)
            .map_or(objs.len(), |e| e + k + 1);
        let body = &objs[k..end];
        Some(
            body.windows(2)
                .filter(|w| w[0].0 == 3 && w[1].0 == 350)
                .map(|w| (w[0].1.clone(), w[1].1.clone()))
                .collect(),
        )
    };
    let root_handle = objs
        .iter()
        .skip(1)
        .find(|x| x.0 == 5)
        .map(|x| x.1.clone())
        .ok_or("root dictionary")?;
    let root = dict(&root_handle).ok_or("root dictionary is not a DICTIONARY")?;
    for key in s.root_keys {
        let h = root
            .iter()
            .find(|(k, _)| k == key)
            .map(|x| x.1.clone())
            .ok_or_else(|| format!("root has no {key}"))?;
        if dict(&h).is_none() {
            return Err(format!("{key} is not a dictionary"));
        }
        if *key == "ACAD_PLOTSTYLENAME"
            && !dict(&h)
                .unwrap_or_default()
                .iter()
                .any(|(k, _)| k == "Normal")
        {
            return Err("no Normal plot style".into());
        }
        if *key == "ACAD_LAYOUT" {
            let entries = dict(&h).unwrap_or_default();
            for l in s.layouts {
                let lh = entries
                    .iter()
                    .find(|(k, _)| k == l)
                    .map(|x| x.1.clone())
                    .ok_or_else(|| format!("no layout {l}"))?;
                // The LAYOUT object exists, is owned by this dictionary, and names a block
                // record that names it back.
                let at = objs
                    .iter()
                    .position(|x| x.0 == 5 && x.1 == lh)
                    .ok_or("layout object")?;
                if objs.get(at - 1) != Some(&(0, "LAYOUT".to_string())) {
                    return Err(format!("{l} is not a LAYOUT"));
                }
                let body: Vec<&(i32, String)> =
                    objs[at..].iter().take_while(|x| x.0 != 0).collect();
                let block_ptr = body
                    .iter()
                    .rev()
                    .find(|x| x.0 == 330)
                    .map(|x| x.1.clone())
                    .ok_or("layout's block record")?;
                let rec = p
                    .iter()
                    .position(|x| x.0 == 5 && x.1 == block_ptr)
                    .ok_or("block record")?;
                let back = p[rec..]
                    .iter()
                    .take_while(|x| x.0 != 0)
                    .find(|x| x.0 == 340)
                    .map(|x| x.1.clone());
                if back.as_deref() != Some(lh.as_str()) {
                    return Err(format!("block record of {l} does not point back"));
                }
            }
        }
    }
    Ok(())
}
