// Written for solidcorex. Apache-2.0.
//! DX4: the DXF writer. Truth: a real's spelling reads back to the same bits through this
//! crate's own tokenizer; every shape the conversion carries is read back from the text it was
//! written as, bit for bit, in R12 and R2000; a run whose stored ends miss by less than the
//! resolution closes into one polyline with its joins reported; a free-form piece written as a
//! polyline stays within its aim of the curve; and each refusal is typed.
//!
//! The reading side is a small entity decoder over `Reader`'s groups, since entities-to-geometry
//! is DX2's; it reads only what the writer writes.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use scx_base::hash::Rng;
use scx_dxf::{
    FreeForm, FreeFormKind, Item, Reader, Tokens, Value, Version, WriteCause, WriteOptions,
    dxf_encoding, spell_real, write_dxf, write_shapes,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    Bezier, Loop2, PathCause, PathShape, PlanarPath, Seg2, Vertex, bulge_arc, exact_piece,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res(mm: f64) -> Resolution {
    Resolution::new(Length::from_mm(mm)).unwrap()
}

// ---- the real spelling -----------------------------------------------------------------

/// The real the tokenizer reads from `spell_real(x)`.
fn read_real(text: &str) -> f64 {
    let file = format!(" 10\n{text}\n");
    let mut t = Tokens::new(file.as_bytes()).unwrap();
    let (mut b, s) = (Budget::unlimited(), Stop::new());
    match t.next_group(&mut b, &s).unwrap().unwrap().value {
        Value::Real(x) => x,
        v => panic!("{v:?}"),
    }
}

fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

#[test]
fn a_reals_spelling_reads_back_to_the_same_bits() {
    let specials = [
        0.0,
        -0.0,
        1.0,
        -1.0,
        0.1,
        0.1 + 0.2,
        1.0 / 3.0,
        f64::MAX,
        -f64::MAX,
        f64::MIN_POSITIVE,
        f64::from_bits(1),
        f64::from_bits(0x000f_ffff_ffff_ffff),
        f64::EPSILON,
        1e-4,
        9.999_999_999_999_999e-5,
        1e15,
        1e16,
        9.999_999_999_999_998e15,
        123_456_789.012_345_68,
        PI,
        1e22,
        1e23,
        5e-324,
        2.5e-8,
    ];
    for x in specials {
        let s = spell_real(x).unwrap();
        assert!(same(read_real(&s), x), "{x:e} spelled {s}");
        assert!(s.is_ascii() && !s.contains('e') && (s.contains('.')), "{s}");
    }
    let mut rng = Rng::new(0xD4);
    for _ in 0..200_000 {
        let x = f64::from_bits(rng.next_u64());
        if !x.is_finite() {
            assert_eq!(spell_real(x), None);
            continue;
        }
        let s = spell_real(x).unwrap();
        assert!(s.len() <= 26, "{s}");
        assert!(same(read_real(&s), x), "{x:e} spelled {s}");
    }
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(spell_real(x), None);
    }
    // The encoding accepts every finite scalar and refuses the rest; the ratio floor is the
    // format's.
    let e = dxf_encoding();
    assert_eq!((e.length)(0.1), Some(0.1));
    assert_eq!((e.dimensionless)(f64::NAN), None);
    assert_eq!(e.min_ellipse_ratio, 1e-6);
}

#[test]
fn the_spelling_is_the_shortest_that_reads_back() {
    // No shorter decimal string of the same shape reads back: dropping the last digit of the
    // mantissa changes the value.
    let mut rng = Rng::new(0xD5);
    for _ in 0..20_000 {
        let x = rng.next_signed_unit() * fmath::powi(10.0, ((rng.next_u64() % 40) as i32) - 20);
        let s = spell_real(x).unwrap();
        let (mantissa, exponent) = match s.split_once('E') {
            Some((m, e)) => (m.to_owned(), format!("E{e}")),
            None => (s.clone(), String::new()),
        };
        let digits = mantissa.chars().filter(char::is_ascii_digit).count();
        if digits > 2 && mantissa.ends_with(|c: char| c.is_ascii_digit() && c != '0') {
            let shorter = format!("{}{exponent}", &mantissa[..mantissa.len() - 1]);
            let y: f64 = shorter.parse().unwrap();
            assert!(!same(y, x), "{s} could be {shorter}");
        }
    }
}

// ---- reading back ----------------------------------------------------------------------

#[derive(Debug, Clone)]
struct Ent {
    kind: String,
    groups: Vec<(i32, G)>,
}

#[derive(Debug, Clone, PartialEq)]
enum G {
    T(String),
    I(i64),
    R(f64),
}

fn entities(text: &str) -> (Vec<Ent>, Vec<(i32, G)>) {
    let mut r = Reader::new(text.as_bytes()).unwrap();
    let (mut b, s) = (Budget::unlimited(), Stop::new());
    let mut section = String::new();
    let (mut ents, mut header): (Vec<Ent>, Vec<(i32, G)>) = (vec![], vec![]);
    while let Some(item) = r.next_item(&mut b, &s).unwrap() {
        match item {
            Item::Section(n) => section = String::from_utf8(n.to_vec()).unwrap(),
            Item::EndSection => section.clear(),
            Item::Group(g) => {
                let v = match g.value {
                    Value::Text(t) => G::T(String::from_utf8(t.to_vec()).unwrap()),
                    Value::Int(i) => G::I(i),
                    Value::Real(x) => G::R(x),
                    _ => panic!(),
                };
                match section.as_str() {
                    "HEADER" => header.push((g.code, v)),
                    "ENTITIES" => {
                        if g.code == 0 {
                            let G::T(k) = v else { panic!() };
                            ents.push(Ent {
                                kind: k,
                                groups: vec![],
                            });
                        } else {
                            ents.last_mut().unwrap().groups.push((g.code, v));
                        }
                    }
                    // TABLES, BLOCKS, OBJECTS: the file model, checked in `corpus.rs`.
                    _ => {}
                }
            }
            _ => {}
        }
    }
    (ents, header)
}

impl Ent {
    fn reals(&self, code: i32) -> Vec<f64> {
        self.groups
            .iter()
            .filter(|(c, _)| *c == code)
            .map(|(_, v)| match v {
                G::R(x) => *x,
                _ => panic!("{code}"),
            })
            .collect()
    }
    fn one(&self, code: i32) -> f64 {
        let v = self.reals(code);
        assert_eq!(v.len(), 1, "{self:?} code {code}");
        v[0]
    }
    fn int(&self, code: i32) -> i64 {
        match self.groups.iter().find(|(c, _)| *c == code).map(|(_, v)| v) {
            Some(G::I(i)) => *i,
            v => panic!("{v:?}"),
        }
    }
    fn pt(&self, c: i32) -> Point2 {
        p(self.one(c), self.one(c + 10))
    }
}

/// Decode the entities back to shapes: R12 polylines are POLYLINE, VERTEX..., SEQEND.
fn decode(ents: &[Ent]) -> Vec<PathShape> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < ents.len() {
        let e = &ents[i];
        i += 1;
        out.push(match e.kind.as_str() {
            "LINE" => PathShape::Line(e.pt(10), e.pt(11)),
            "CIRCLE" => PathShape::Circle {
                c: e.pt(10),
                r: e.one(40),
            },
            "ARC" => PathShape::Arc {
                c: e.pt(10),
                r: e.one(40),
                a0: e.one(50),
                a1: e.one(51),
            },
            "ELLIPSE" => PathShape::Ellipse {
                c: e.pt(10),
                major: Vec2::new(e.one(11), e.one(21)),
                ratio: e.one(40),
                t0: e.one(41),
                t1: e.one(42),
            },
            "SPLINE" => {
                let flags = e.int(70);
                let ctrl: Vec<Point2> = e
                    .reals(10)
                    .into_iter()
                    .zip(e.reals(20))
                    .map(|(x, y)| p(x, y))
                    .collect();
                assert_eq!(ctrl.len() as i64, e.int(73));
                assert_eq!(e.reals(40).len() as i64, e.int(72));
                PathShape::Spline {
                    degree: u8::try_from(e.int(71)).unwrap(),
                    knots: e.reals(40),
                    ctrl,
                    weights: (flags & 4 != 0).then(|| e.reals(41)),
                }
            }
            "LWPOLYLINE" => {
                let mut vertices: Vec<Vertex> = vec![];
                let mut x = None;
                for (c, v) in &e.groups {
                    match (c, v) {
                        (10, G::R(a)) => x = Some(*a),
                        (20, G::R(y)) => vertices.push(Vertex {
                            at: p(x.take().unwrap(), *y),
                            bulge: 0.0,
                        }),
                        (42, G::R(b)) => vertices.last_mut().unwrap().bulge = *b,
                        _ => {}
                    }
                }
                assert_eq!(vertices.len() as i64, e.int(90));
                PathShape::BulgedPolyline {
                    vertices,
                    closed: e.int(70) & 1 == 1,
                }
            }
            "POLYLINE" => {
                let closed = e.int(70) & 1 == 1;
                let mut vertices = vec![];
                while ents[i].kind == "VERTEX" {
                    let v = &ents[i];
                    let b = if v.groups.iter().any(|(c, _)| *c == 42) {
                        v.one(42)
                    } else {
                        0.0
                    };
                    vertices.push(Vertex {
                        at: v.pt(10),
                        bulge: b,
                    });
                    i += 1;
                }
                assert_eq!(ents[i].kind, "SEQEND");
                i += 1;
                PathShape::BulgedPolyline { vertices, closed }
            }
            k => panic!("{k}"),
        });
    }
    out
}

fn bits_eq(a: &[PathShape], b: &[PathShape]) -> bool {
    a == b && format!("{a:?}") == format!("{b:?}")
}

fn opts(version: Version) -> WriteOptions<'static> {
    WriteOptions {
        version,
        ..WriteOptions::default()
    }
}

// ---- the property: read(write(p)) = p --------------------------------------------------

fn coord(rng: &mut Rng) -> f64 {
    rng.next_signed_unit() * fmath::powi(10.0, ((rng.next_u64() % 7) as i32) - 2)
}

fn random_shape(rng: &mut Rng, r2000: bool) -> PathShape {
    let kind = rng.next_u64() % if r2000 { 6 } else { 4 };
    let pt = |rng: &mut Rng| p(coord(rng), coord(rng));
    match kind {
        0 => PathShape::Line(pt(rng), pt(rng)),
        1 => PathShape::Circle {
            c: pt(rng),
            r: coord(rng).abs() + 1e-3,
        },
        2 => PathShape::Arc {
            c: pt(rng),
            r: coord(rng).abs() + 1e-3,
            a0: rng.next_f64() * 360.0,
            a1: rng.next_f64() * 360.0,
        },
        3 => {
            let n = 2 + (rng.next_u64() % 6) as usize;
            PathShape::BulgedPolyline {
                vertices: (0..n)
                    .map(|_| Vertex {
                        at: pt(rng),
                        bulge: if rng.next_u64() & 1 == 0 {
                            0.0
                        } else {
                            rng.next_signed_unit()
                        },
                    })
                    .collect(),
                closed: rng.next_u64() & 1 == 0,
            }
        }
        4 => PathShape::Ellipse {
            c: pt(rng),
            major: Vec2::new(coord(rng), coord(rng)),
            ratio: 1e-6 + rng.next_f64(),
            t0: rng.next_f64() * TAU,
            t1: rng.next_f64() * TAU,
        },
        _ => {
            let degree = 1 + (rng.next_u64() % 4) as usize;
            let n = degree + 1 + (rng.next_u64() % 3) as usize;
            let mut knots = vec![0.0; degree + 1];
            let inner = n - degree - 1;
            let mut last = 0.0;
            for _ in 0..inner {
                last += rng.next_f64();
                knots.push(last);
            }
            knots.extend(vec![last + 1.0; degree + 1]);
            PathShape::Spline {
                degree: degree as u8,
                knots,
                ctrl: (0..n).map(|_| pt(rng)).collect(),
                weights: (rng.next_u64() & 1 == 0)
                    .then(|| (0..n).map(|_| 0.1 + rng.next_f64()).collect()),
            }
        }
    }
}

#[test]
fn every_shape_reads_back_bit_for_bit_in_both_versions() {
    let mut rng = Rng::new(0xD41);
    for version in [Version::R12, Version::R2000] {
        let o = opts(version);
        for _ in 0..400 {
            let shape = random_shape(&mut rng, version == Version::R2000);
            let text = write_shapes(core::slice::from_ref(&shape), &o)
                .unwrap()
                .text;
            let back = decode(&entities(&text).0);
            assert!(
                bits_eq(&back, core::slice::from_ref(&shape)),
                "{version:?}: {shape:?} -> {back:?}"
            );
        }
    }
    // Several at once, in order, with unique handles in R2000.
    let shapes: Vec<PathShape> = (0..50).map(|_| random_shape(&mut rng, true)).collect();
    let w = write_shapes(&shapes, &opts(Version::R2000)).unwrap();
    let (ents, header) = entities(&w.text);
    assert!(bits_eq(&decode(&ents), &shapes));
    let handles: Vec<u64> = ents
        .iter()
        .map(|e| match e.groups.iter().find(|(c, _)| *c == 5) {
            Some((_, G::T(h))) => u64::from_str_radix(h, 16).unwrap(),
            g => panic!("{g:?}"),
        })
        .collect();
    assert!(handles.windows(2).all(|w| w[0] < w[1]));
    let Some((_, G::T(seed))) = header.iter().find(|(c, _)| *c == 5) else {
        panic!()
    };
    assert!(u64::from_str_radix(seed, 16).unwrap() > *handles.last().unwrap());
    assert!(header.contains(&(1, G::T("AC1015".into()))));
}

// ---- paths -------------------------------------------------------------------------------

fn random_piece(rng: &mut Rng) -> Seg2 {
    let pt = |rng: &mut Rng| p(coord(rng), coord(rng));
    match rng.next_u64() % 6 {
        0 => Seg2::Line {
            a: pt(rng),
            b: pt(rng),
        },
        1 => Seg2::Arc {
            centre: pt(rng),
            radius: coord(rng).abs() + 0.01,
            start: rng.next_signed_unit() * 3.0,
            sweep: 0.05 + rng.next_f64() * 3.0,
        },
        2 => Seg2::Arc {
            centre: pt(rng),
            radius: coord(rng).abs() + 0.01,
            start: rng.next_signed_unit() * 3.0,
            sweep: -(0.05 + rng.next_f64() * 3.0),
        },
        3 => Seg2::Arc {
            centre: pt(rng),
            radius: coord(rng).abs() + 0.01,
            start: 0.0,
            sweep: TAU,
        },
        4 => {
            // A quarter of an ellipse: a, apex, b on semi-diameters, weight 1 / sqrt 2.
            let (c, u, v) = (
                pt(rng),
                Vec2::new(1.0 + rng.next_f64(), rng.next_f64()),
                Vec2::new(-rng.next_f64(), 1.0 + rng.next_f64()),
            );
            Seg2::Conic {
                a: p(c.x + u.x, c.y + u.y),
                apex: p(c.x + u.x + v.x, c.y + u.y + v.y),
                b: p(c.x + v.x, c.y + v.y),
                w: FRAC_1_SQRT_2,
            }
        }
        _ => {
            let n = 5 + (rng.next_u64() % 4) as usize;
            let pts: Vec<Point2> = (0..n).map(|_| pt(rng)).collect();
            Seg2::Bezier(Bezier::new(&pts).unwrap())
        }
    }
}

#[test]
fn pieces_read_back_as_their_certified_conversion() {
    let mut rng = Rng::new(0xD42);
    let enc = dxf_encoding();
    for _ in 0..300 {
        let n = 1 + (rng.next_u64() % 8) as usize;
        let pieces: Vec<Seg2> = (0..n).map(|_| random_piece(&mut rng)).collect();
        let expected: Vec<PathShape> = pieces
            .iter()
            .enumerate()
            .map(|(i, s)| exact_piece(s, i, n, enc).unwrap())
            .collect();
        // Without a join each piece is its own entity, in order.
        let o = WriteOptions {
            join: None,
            ..opts(Version::R2000)
        };
        let w = write_dxf(&[PlanarPath::Open(&pieces)], &o).unwrap();
        assert!(w.joins.is_empty());
        let back = decode(&entities(&w.text).0);
        assert!(bits_eq(&back, &expected), "{pieces:?}\n{back:?}");
    }
}

fn square(miss: f64) -> Vec<Seg2> {
    vec![
        Seg2::Line {
            a: p(0.0, 0.0),
            b: p(10.0, 0.0),
        },
        Seg2::Line {
            a: p(10.0 + miss, 0.0),
            b: p(10.0, 10.0),
        },
        Seg2::Line {
            a: p(10.0, 10.0 + miss),
            b: p(0.0, 10.0),
        },
        Seg2::Line {
            a: p(0.0, 10.0 - miss),
            b: p(0.0, 0.0),
        },
    ]
}

#[test]
fn a_run_whose_ends_miss_by_less_than_the_resolution_closes_with_its_joins_reported() {
    let sq = square(5e-5);
    for version in [Version::R12, Version::R2000] {
        let o = WriteOptions {
            join: Some(res(1e-4)),
            ..opts(version)
        };
        let w = write_dxf(&[PlanarPath::Open(&sq)], &o).unwrap();
        assert_eq!(w.joins.len(), 4);
        assert!(w.joins.iter().all(|j| j.path == 0 && j.join.gap <= 1e-4));
        assert_eq!((w.counts.polylines, w.counts.lines), (1, 0));
        let shapes = decode(&entities(&w.text).0);
        let [PathShape::BulgedPolyline { vertices, closed }] = shapes.as_slice() else {
            panic!("{shapes:?}")
        };
        assert!(*closed && vertices.len() == 4 && vertices.iter().all(|v| v.bulge == 0.0));
        // Each vertex is the midpoint of the two ends it joined.
        for v in vertices {
            assert!(w.joins.iter().any(|j| j.join.at == v.at), "{v:?}");
        }
        assert_eq!(w.max_deviation, 0.0);
    }
    // At a resolution below the miss nothing but the exact corner joins: separate entities.
    let o = WriteOptions {
        join: Some(res(1e-6)),
        ..opts(Version::R2000)
    };
    let w = write_dxf(&[PlanarPath::Open(&sq)], &o).unwrap();
    assert_eq!(w.joins.len(), 1);
    assert_eq!(w.joins[0].join.gap, 0.0);
    // Three lines in a chain (one polyline) and one alone.
    assert_eq!((w.counts.polylines, w.counts.lines), (1, 2));
    // No joining at all: four LINEs.
    let w = write_dxf(
        &[PlanarPath::Open(&sq)],
        &WriteOptions {
            join: None,
            ..opts(Version::R2000)
        },
    )
    .unwrap();
    assert_eq!((w.counts.polylines, w.counts.lines), (0, 4));
}

#[test]
fn a_stadium_of_lines_and_arcs_closes_into_one_bulged_polyline_close_to_its_source() {
    // Two lines and two half circles of radius 2: a 10 x 4 stadium, drawn with the arcs'
    // computed ends 3e-5 off the lines' stored ends.
    let r = 2.0;
    let lines_arcs = vec![
        Seg2::Line {
            a: p(0.0, -r),
            b: p(10.0, -r),
        },
        Seg2::Arc {
            centre: p(10.0, 0.0),
            radius: r,
            start: -FRAC_PI_2,
            sweep: PI,
        },
        Seg2::Line {
            a: p(10.0 + 3e-5, r),
            b: p(0.0, r),
        },
        Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: r,
            start: FRAC_PI_2,
            sweep: PI,
        },
    ];
    for version in [Version::R12, Version::R2000] {
        let o = WriteOptions {
            join: Some(res(1e-4)),
            ..opts(version)
        };
        let w = write_dxf(&[PlanarPath::Open(&lines_arcs)], &o).unwrap();
        assert_eq!(w.counts.polylines, 1, "{}", w.text);
        assert!(w.joins.len() >= 3);
        assert!(w.max_deviation <= 1e-4, "{}", w.max_deviation);
        let shapes = decode(&entities(&w.text).0);
        let [PathShape::BulgedPolyline { vertices, closed }] = shapes.as_slice() else {
            panic!("{shapes:?}")
        };
        assert!(*closed);
        // A semicircle has bulge exactly +-1 and the arcs are counter-clockwise.
        let bulged: Vec<f64> = vertices
            .iter()
            .map(|v| v.bulge)
            .filter(|b| *b != 0.0)
            .collect();
        assert_eq!(bulged, [1.0, 1.0], "{vertices:?}");
        // Each written arc stands within the resolution of its source circle: the arc
        // reconstructed from vertex, bulge and next vertex has the radius 2 to within it.
        let n = vertices.len();
        for (i, v) in vertices.iter().enumerate() {
            if v.bulge != 0.0 {
                let Seg2::Arc { radius, .. } = bulge_arc(*v, vertices[(i + 1) % n].at).unwrap()
                else {
                    panic!()
                };
                assert!((radius - r).abs() < 1e-4, "{radius}");
            }
        }
    }
}

#[test]
fn an_arc_longer_than_a_half_turn_is_split_and_a_lone_arc_is_an_arc_entity() {
    let big = Seg2::Arc {
        centre: p(0.0, 0.0),
        radius: 1.0,
        start: 0.0,
        sweep: 1.5 * PI,
    };
    let back = Seg2::Line {
        a: big.end().unwrap(),
        b: big.start().unwrap(),
    };
    let o = WriteOptions {
        join: Some(res(1e-9)),
        ..opts(Version::R2000)
    };
    let w = write_dxf(&[PlanarPath::Open(&[big, back])], &o).unwrap();
    let shapes = decode(&entities(&w.text).0);
    let [PathShape::BulgedPolyline { vertices, closed }] = shapes.as_slice() else {
        panic!("{shapes:?}")
    };
    // Arc half, arc half, then the closing line: three vertices, the first two with bulge
    // tan(3 pi / 16), the last straight.
    assert!(*closed && vertices.len() == 3, "{vertices:?}");
    let want = fmath::tan(1.5 * PI / 8.0);
    assert_eq!(vertices[0].bulge, want);
    assert_eq!(vertices[1].bulge, want);
    assert_eq!(vertices[2].bulge, 0.0);
    // Alone, the same arc is an ARC entity in certified degrees.
    let w = write_dxf(&[PlanarPath::Open(&[big])], &o).unwrap();
    assert_eq!(w.counts.arcs, 1);
    let shapes = decode(&entities(&w.text).0);
    assert!(bits_eq(
        &shapes,
        &[exact_piece(&big, 0, 1, dxf_encoding()).unwrap()]
    ));
}

#[test]
fn a_closed_loop_that_is_a_circle_or_an_ellipse_is_written_as_one() {
    let circle = Loop2 {
        segs: (0..4)
            .map(|i| Seg2::Arc {
                centre: p(1.0, 2.0),
                radius: 3.0,
                start: f64::from(i) * FRAC_PI_2,
                sweep: FRAC_PI_2,
            })
            .collect(),
    };
    let w = write_dxf(&[PlanarPath::Closed(&circle)], &opts(Version::R12)).unwrap();
    assert_eq!(w.counts.circles, 1);
    assert_eq!(
        decode(&entities(&w.text).0),
        [PathShape::Circle {
            c: p(1.0, 2.0),
            r: 3.0
        }]
    );
    let (c, u, v) = (p(3.0, -2.0), Vec2::new(5.0, 0.0), Vec2::new(0.0, 2.0));
    let axes = [u, v, -u, -v];
    let at = |i: usize| p(c.x + axes[i % 4].x, c.y + axes[i % 4].y);
    let ellipse = Loop2 {
        segs: (0..4)
            .map(|i| Seg2::Conic {
                a: at(i),
                apex: p(at(i).x + axes[(i + 1) % 4].x, at(i).y + axes[(i + 1) % 4].y),
                b: at(i + 1),
                w: FRAC_1_SQRT_2,
            })
            .collect(),
    };
    let w = write_dxf(&[PlanarPath::Closed(&ellipse)], &opts(Version::R2000)).unwrap();
    assert_eq!(w.counts.ellipses, 1);
    let [
        PathShape::Ellipse {
            c: ec,
            major,
            ratio,
            t0,
            t1,
        },
    ] = decode(&entities(&w.text).0)[..]
    else {
        panic!()
    };
    assert_eq!(ec, c);
    assert!((major.length() - 5.0).abs() < 1e-12 && (ratio - 0.4).abs() < 1e-12);
    assert_eq!((t0, t1), (0.0, TAU));
}

// ---- free-form pieces as polylines within an aim ----------------------------------------

fn dist_to_polyline(q: Point2, pts: &[Vertex], closed: bool) -> f64 {
    let n = pts.len();
    let edges = if closed { n } else { n - 1 };
    (0..edges)
        .map(|i| {
            let (a, b) = (pts[i].at, pts[(i + 1) % n].at);
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            let l2 = dx * dx + dy * dy;
            let t = if l2 > 0.0 {
                (((q.x - a.x) * dx + (q.y - a.y) * dy) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            fmath::hypot(q.x - (a.x + t * dx), q.y - (a.y + t * dy))
        })
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn free_form_pieces_as_polylines_stay_within_their_aim() {
    let ellipse_quarter = Seg2::Conic {
        a: p(5.0, 0.0),
        apex: p(5.0, 2.0),
        b: p(0.0, 2.0),
        w: FRAC_1_SQRT_2,
    };
    let bezier = Seg2::Bezier(
        Bezier::new(&[
            p(0.0, 0.0),
            p(3.0, 6.0),
            p(6.0, -6.0),
            p(9.0, 5.0),
            p(12.0, 0.0),
        ])
        .unwrap(),
    );
    let cubic = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 4.0),
        p2: p(3.0, 4.0),
        p3: p(4.0, 0.0),
    };
    let hyper = Seg2::Conic {
        a: p(0.0, -2.0),
        apex: p(4.0, 0.0),
        b: p(0.0, 2.0),
        w: 2.0,
    };
    for version in [Version::R12, Version::R2000] {
        for aim in [0.1, 1e-3, 1e-5] {
            let o = WriteOptions {
                free_form: FreeForm::Polyline { aim: res(aim) },
                join: None,
                ..opts(version)
            };
            for piece in [ellipse_quarter, bezier, cubic, hyper] {
                let w = write_dxf(&[PlanarPath::Open(&[piece])], &o).unwrap();
                assert_eq!(
                    (w.counts.ellipses, w.counts.splines, w.counts.polylines),
                    (0, 0, 1)
                );
                let shapes = decode(&entities(&w.text).0);
                let [PathShape::BulgedPolyline { vertices, closed }] = shapes.as_slice() else {
                    panic!()
                };
                assert!(vertices.iter().all(|v| v.bulge == 0.0));
                // The curve's own points, from de Casteljau on the homogeneous controls.
                let (ctrl, wts): (Vec<Point2>, Vec<f64>) = match piece {
                    Seg2::Conic { a, apex, b, w } => (vec![a, apex, b], vec![1.0, w, 1.0]),
                    Seg2::Cubic { p0, p1, p2, p3 } => (vec![p0, p1, p2, p3], vec![1.0; 4]),
                    Seg2::Bezier(b) => (b.controls().to_vec(), vec![1.0; b.controls().len()]),
                    _ => unreachable!(),
                };
                for k in 0..=400 {
                    let t = f64::from(k) / 400.0;
                    let q = rational_bezier(&ctrl, &wts, t);
                    let d = dist_to_polyline(q, vertices, *closed);
                    assert!(d <= aim, "{piece:?} aim {aim}: {d} at t={t}");
                }
                // The ends are the piece's own, bit for bit.
                // (A conic that is an ellipse is written from its parameters: its ends are the
                // piece's to within rounding, a Bézier's are its controls exactly.)
                let (first, last) = (vertices[0].at, vertices[vertices.len() - 1].at);
                if matches!(piece, Seg2::Conic { w, .. } if w < 1.0) {
                    assert!(point_gap(first, ctrl[0]) < 1e-12 && point_gap(last, ctrl[2]) < 1e-12);
                } else {
                    assert_eq!((first, last), (ctrl[0], ctrl[ctrl.len() - 1]));
                }
            }
        }
    }
}

fn point_gap(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

fn rational_bezier(ctrl: &[Point2], w: &[f64], t: f64) -> Point2 {
    let mut pts: Vec<[f64; 3]> = ctrl
        .iter()
        .zip(w)
        .map(|(c, w)| [c.x * w, c.y * w, *w])
        .collect();
    while pts.len() > 1 {
        pts = pts
            .windows(2)
            .map(|q| {
                [
                    q[0][0] * (1.0 - t) + q[1][0] * t,
                    q[0][1] * (1.0 - t) + q[1][1] * t,
                    q[0][2] * (1.0 - t) + q[1][2] * t,
                ]
            })
            .collect();
    }
    p(pts[0][0] / pts[0][2], pts[0][1] / pts[0][2])
}

#[test]
fn an_ellipse_arc_as_a_polyline_stays_within_its_aim_and_a_whole_one_closes() {
    let (c, major, ratio) = (p(1.0, -1.0), Vec2::new(6.0, 8.0), 0.3);
    let whole = PathShape::Ellipse {
        c,
        major,
        ratio,
        t0: 0.0,
        t1: TAU,
    };
    let arc = PathShape::Ellipse {
        c,
        major,
        ratio,
        t0: 0.5,
        t1: 4.0,
    };
    for aim in [0.5, 1e-3] {
        let o = WriteOptions {
            free_form: FreeForm::Polyline { aim: res(aim) },
            ..opts(Version::R2000)
        };
        for (shape, t0, t1, closed_expected) in [(&whole, 0.0, TAU, true), (&arc, 0.5, 4.0, false)]
        {
            let w = write_shapes(core::slice::from_ref(shape), &o).unwrap();
            let shapes = decode(&entities(&w.text).0);
            let [PathShape::BulgedPolyline { vertices, closed }] = shapes.as_slice() else {
                panic!()
            };
            assert_eq!(*closed, closed_expected);
            for k in 0..=2000 {
                let t = t0 + (t1 - t0) * f64::from(k) / 2000.0;
                let (s, co) = fmath::sin_cos(t);
                let q = p(
                    c.x + major.x * co - major.y * ratio * s,
                    c.y + major.y * co + major.x * ratio * s,
                );
                assert!(
                    dist_to_polyline(q, vertices, *closed) <= aim,
                    "aim {aim} t {t}"
                );
            }
        }
    }
}

// ---- refusals and structure -----------------------------------------------------------------

#[test]
fn r12_has_no_ellipse_or_spline_and_says_so() {
    let ellipse = Seg2::Conic {
        a: p(5.0, 0.0),
        apex: p(5.0, 2.0),
        b: p(0.0, 2.0),
        w: FRAC_1_SQRT_2,
    };
    let cubic = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 4.0),
        p2: p(3.0, 4.0),
        p3: p(4.0, 0.0),
    };
    for (piece, kind) in [
        (ellipse, FreeFormKind::Ellipse),
        (cubic, FreeFormKind::Spline),
    ] {
        let e = write_dxf(&[PlanarPath::Open(&[piece])], &opts(Version::R12)).unwrap_err();
        assert_eq!(
            e.cause,
            WriteCause::NeedsVersion {
                shape: kind,
                version: Version::R12
            }
        );
        assert_eq!(e.path, Some(0));
        assert_eq!(e.name(), "write_needs_version");
        // the caller's ask: R12 has no such entity (row PF3739)
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
        // R2000 writes them as entities.
        assert!(write_dxf(&[PlanarPath::Open(&[piece])], &opts(Version::R2000)).is_ok());
    }
    // R12 writes a polyline as POLYLINE, VERTEX and SEQEND, with no handles.
    let line2 = [
        Seg2::Line {
            a: p(0.0, 0.0),
            b: p(1.0, 0.0),
        },
        Seg2::Line {
            a: p(1.0, 0.0),
            b: p(1.0, 1.0),
        },
    ];
    let w = write_dxf(&[PlanarPath::Open(&line2)], &opts(Version::R12)).unwrap();
    let kinds: Vec<String> = entities(&w.text).0.into_iter().map(|e| e.kind).collect();
    assert_eq!(kinds, ["POLYLINE", "VERTEX", "VERTEX", "VERTEX", "SEQEND"]);
    assert!(!w.text.contains("AcDb"));
}

#[test]
fn refusals_are_typed_and_name_the_path_and_the_piece() {
    let ok = Seg2::Line {
        a: p(0.0, 0.0),
        b: p(1.0, 0.0),
    };
    let bad_arc = Seg2::Arc {
        centre: p(0.0, 0.0),
        radius: -1.0,
        start: 0.0,
        sweep: 1.0,
    };
    let e = write_dxf(
        &[PlanarPath::Open(&[ok]), PlanarPath::Open(&[ok, bad_arc])],
        &opts(Version::R2000),
    )
    .unwrap_err();
    assert_eq!(e.path, Some(1));
    let WriteCause::Path(r) = e.cause else {
        panic!("{e:?}")
    };
    assert_eq!(
        (r.piece.map(|p| (p.index, p.total)), r.cause),
        (Some((1, 2)), PathCause::ArcRadius)
    );
    assert_eq!(e.name(), "path_arc_radius");
    assert_eq!(
        e.to_string(),
        "path 1: piece 1 of 2: arc radius must be positive"
    );
    for layer in ["", "a<b", "a b\n", "é", "x:y", &"l".repeat(256)] {
        let e = write_dxf(
            &[PlanarPath::Open(&[ok])],
            &WriteOptions {
                layer,
                ..opts(Version::R2000)
            },
        )
        .unwrap_err();
        assert_eq!(e.cause, WriteCause::Layer, "{layer:?}");
        assert_eq!(e.path, None);
    }
    let w = write_dxf(
        &[PlanarPath::Open(&[ok])],
        &WriteOptions {
            layer: "OUTLINE",
            ..opts(Version::R2000)
        },
    )
    .unwrap();
    assert!(
        entities(&w.text).0[0]
            .groups
            .contains(&(8, G::T("OUTLINE".into())))
    );
    // The budget.
    let e = write_dxf(
        &[PlanarPath::Open(&[ok])],
        &WriteOptions {
            max_bytes: 100,
            ..opts(Version::R2000)
        },
    )
    .unwrap_err();
    assert_eq!(e.cause, WriteCause::OutputBudget);
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted);
    // An aim finer than the curve's coordinates hold.
    let far = Seg2::Conic {
        a: p(1e9, 0.0),
        apex: p(1e9, 2.0),
        b: p(1e9 - 5.0, 2.0),
        w: FRAC_1_SQRT_2,
    };
    let o = WriteOptions {
        free_form: FreeForm::Polyline { aim: res(1e-12) },
        join: None,
        ..opts(Version::R2000)
    };
    assert_eq!(
        write_dxf(&[PlanarPath::Open(&[far])], &o)
            .unwrap_err()
            .cause,
        WriteCause::AimTooFine
    );
    // A NaN coordinate is DX3's refusal, with its piece.
    let nan = Seg2::Line {
        a: p(f64::NAN, 0.0),
        b: p(1.0, 0.0),
    };
    let e = write_dxf(&[PlanarPath::Open(&[nan])], &opts(Version::R2000)).unwrap_err();
    assert_eq!(e.name(), "path_non_finite_coordinate");
}

#[test]
fn the_file_is_sections_the_reader_reads() {
    let w = write_dxf(&[PlanarPath::Open(&square(0.0))], &opts(Version::R2000)).unwrap();
    let mut r = Reader::new(w.text.as_bytes()).unwrap();
    let (mut b, s) = (Budget::unlimited(), Stop::new());
    let mut names = vec![];
    while let Some(item) = r.next_item(&mut b, &s).unwrap() {
        if let Item::Section(n) = item {
            names.push(String::from_utf8(n.to_vec()).unwrap());
        }
    }
    assert_eq!(
        names,
        [
            "HEADER", "CLASSES", "TABLES", "BLOCKS", "ENTITIES", "OBJECTS"
        ]
    );
    // The bare form is DX4's file: a header and the entities.
    let bare = WriteOptions {
        file: scx_dxf::FileModel::Entities,
        ..opts(Version::R2000)
    };
    let w = write_dxf(&[PlanarPath::Open(&square(0.0))], &bare).unwrap();
    let mut r = Reader::new(w.text.as_bytes()).unwrap();
    let mut names = vec![];
    while let Some(item) = r.next_item(&mut b, &s).unwrap() {
        if let Item::Section(n) = item {
            names.push(String::from_utf8(n.to_vec()).unwrap());
        }
    }
    assert_eq!(names, ["HEADER", "ENTITIES"]);
    assert!(w.text.starts_with("  0\nSECTION\n  2\nHEADER\n"));
    assert!(w.text.ends_with("  0\nEOF\n"));
}

// ---- DX2's reader reads what the writer writes ----------------------------------------------

#[test]
fn the_entity_reader_reads_the_written_geometry_back() {
    use scx_dxf::{Geometry, read};
    use scx_planar::Segment;
    let pieces = [
        Seg2::Line {
            a: p(0.1, 0.2),
            b: p(3.3, -4.4),
        },
        Seg2::Arc {
            centre: p(1.0, 1.0),
            radius: 2.0,
            start: 0.0,
            sweep: FRAC_PI_2,
        },
        Seg2::Arc {
            centre: p(5.0, 5.0),
            radius: 1.5,
            start: 0.0,
            sweep: TAU,
        },
        Seg2::Conic {
            a: p(5.0, 0.0),
            apex: p(5.0, 2.0),
            b: p(0.0, 2.0),
            w: FRAC_1_SQRT_2,
        },
    ];
    let o = WriteOptions {
        join: None,
        ..opts(Version::R2000)
    };
    let w = write_dxf(&[PlanarPath::Open(&pieces)], &o).unwrap();
    let (mut b, s) = (Budget::unlimited(), Stop::new());
    let d = read(w.text.as_bytes(), &mut b, &s).unwrap();
    assert_eq!(d.entities.len(), 4);
    assert!(d.skipped.is_empty());
    let geo: Vec<&Geometry> = d.entities.iter().map(|e| &e.geometry).collect();
    let Geometry::Segment(Segment::Line { start, end }) = geo[0] else {
        panic!("{:?}", geo[0])
    };
    assert_eq!((*start, *end), (p(0.1, 0.2), p(3.3, -4.4)));
    assert!(matches!(geo[1], Geometry::Segment(Segment::Arc { .. })));
    let Geometry::Segment(Segment::Circle { centre, radius, .. }) = geo[2] else {
        panic!("{:?}", geo[2])
    };
    assert_eq!((*centre, *radius), (p(5.0, 5.0), 1.5));
    assert!(matches!(geo[3], Geometry::Ellipse(_)));
    // A closed joined run comes back as one closed path.
    let w = write_dxf(
        &[PlanarPath::Open(&square(5e-5))],
        &WriteOptions {
            join: Some(res(1e-4)),
            ..opts(Version::R12)
        },
    )
    .unwrap();
    let d = read(w.text.as_bytes(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let [e] = d.entities.as_slice() else {
        panic!("{:?}", d.entities)
    };
    let Geometry::Path(path) = &e.geometry else {
        panic!("{:?}", e.geometry)
    };
    assert!(path.closed && path.segments.len() == 4);
}
