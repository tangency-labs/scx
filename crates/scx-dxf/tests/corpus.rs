// Written for solidcorex. Apache-2.0.
//! DX5: the generated corpus (`scx_testkit::dxf`) read in all three forms and checked against
//! each case's closed-form truth: exact ends for quadrant arcs and bulges, a bulge's sweep
//! `4 atan b` and radius `chord (1 + b^2)/(4 |b|)`, the extrusion `(0,0,-1)` as an x mirror,
//! elevation and thickness, the whole `$INSUNITS` table by its rationals, names decoded by
//! code page, nested inserts and arrays composed exactly, and the hostile cases refused with
//! their cause.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_dxf::{
    Drawing, DxfCause, DxfError, Geometry, Malformed, Normal, SplineSource, Units, Unsupported,
    read,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs::fit::{Param, parameters};
use scx_planar::Segment;
use scx_testkit::dxf::{Case, Expect, Outcome, Shape, corpus};

const TAU: f64 = core::f64::consts::TAU;

fn p2(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn dist(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

/// The counter-clockwise angle in `[0, 2 pi)` from `a` to `b`.
fn ccw(a: (f64, f64), b: (f64, f64)) -> f64 {
    fmath::atan2(a.0 * b.1 - a.1 * b.0, a.0 * b.0 + a.1 * b.1).rem_euclid(TAU)
}

fn cause_name(e: &DxfError) -> String {
    match e.cause {
        DxfCause::Malformed(m) => match m {
            Malformed::MissingGroup { code } => format!("MissingGroup:{code}"),
            Malformed::DuplicateGroup { code } => format!("DuplicateGroup:{code}"),
            Malformed::BadValue { code } => format!("BadValue:{code}"),
            Malformed::VertexCount { .. } => "VertexCount".into(),
            Malformed::ZeroChord => "ZeroChord".into(),
            Malformed::MissingSeqend => "MissingSeqend".into(),
            Malformed::DuplicateBlock => "DuplicateBlock".into(),
            other => format!("{other:?}"),
        },
        DxfCause::Unsupported(Unsupported::Dwg) => "Dwg".into(),
        other => format!("{other:?}"),
    }
}

/// The `$INSUNITS` table as exact rationals `(numerator, denominator)` of metres.
fn rational(code: i64) -> Option<(f64, f64)> {
    Some(match code {
        1 => (254.0, 1e4),
        2 => (3048.0, 1e4),
        3 => (1609344.0, 1e3),
        4 => (1.0, 1e3),
        5 => (1.0, 1e2),
        6 => (1.0, 1.0),
        7 => (1e3, 1.0),
        8 => (254.0, 1e10),
        9 => (254.0, 1e7),
        10 => (9144.0, 1e4),
        11 => (1.0, 1e10),
        12 => (1.0, 1e9),
        13 => (1.0, 1e6),
        14 => (1.0, 10.0),
        15 => (10.0, 1.0),
        16 => (100.0, 1.0),
        17 => (1e9, 1.0),
        18 => (149597870700.0, 1.0),
        19 => (9460730472580800.0, 1.0),
        21 => (1200.0, 3937.0),
        22 => (100.0, 3937.0),
        23 => (3600.0, 3937.0),
        24 => (6336000.0, 3937.0),
        _ => return None,
    })
}

fn check_units(d: &Drawing, units: Option<i64>, what: &str) {
    match units {
        None | Some(0) => assert_eq!(d.units, Units::Unitless, "{what}"),
        Some(20) => {
            let Units::Known {
                code: 20,
                metres_per_unit,
            } = d.units
            else {
                panic!("{what}")
            };
            let want = 149597870700.0 * 648000.0 / core::f64::consts::PI;
            assert!(near(metres_per_unit, want, 1e-12 * want), "{what}");
        }
        Some(u) => match rational(u) {
            Some((n, den)) => {
                assert_eq!(
                    d.units,
                    Units::Known {
                        code: u as u8,
                        metres_per_unit: n / den
                    },
                    "{what}"
                );
            }
            None => assert_eq!(d.units, Units::Unknown { code: u }, "{what}"),
        },
    }
}

fn check_entity(d: &Drawing, e: &scx_dxf::Entity, x: &Expect, what: &str) {
    let sign = if x.down { -1.0 } else { 1.0 };
    let mx = |p: [f64; 2]| {
        if x.down {
            Point2::new(-p[0], p[1])
        } else {
            p2(p)
        }
    };
    assert_eq!(
        d.layer(e.layer).unwrap().0.to_ascii_lowercase(),
        x.layer.to_ascii_lowercase().into_bytes(),
        "{what}: layer"
    );
    assert_eq!(
        e.normal,
        if x.down { Normal::Down } else { Normal::Up },
        "{what}"
    );
    // Lines, ellipses and splines are world entities: their height is not turned by the normal.
    let wcs = matches!(
        x.shape,
        Shape::Line { .. } | Shape::Ellipse { .. } | Shape::Spline { .. } | Shape::FitSpline { .. }
    );
    assert_eq!(
        e.elevation,
        if wcs { x.z } else { sign * x.z } + 0.0,
        "{what}: elevation"
    );
    assert_eq!(e.thickness, sign * x.thickness + 0.0, "{what}: thickness");
    let sense = if x.down {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    match (&x.shape, &e.geometry) {
        (Shape::Point { p }, Geometry::Point(q)) => assert_eq!(*q, mx(*p), "{what}"),
        (Shape::Line { a, b }, Geometry::Segment(s)) => {
            assert_eq!(*s, Segment::line(p2(*a), p2(*b)), "{what}")
        }
        (Shape::Circle { c, r }, Geometry::Segment(s)) => {
            assert_eq!(*s, Segment::circle(mx(*c), *r, sense), "{what}")
        }
        (
            Shape::Arc {
                c,
                r,
                a0,
                a1,
                exact,
            },
            Geometry::Segment(Segment::Arc {
                centre,
                start,
                end,
                sense: s,
            }),
        ) => {
            assert_eq!((*centre, *s), (mx(*c), sense), "{what}");
            match exact {
                Some((sa, ea)) => {
                    assert_eq!((*start, *end), (mx(*sa), mx(*ea)), "{what}: quadrant ends")
                }
                None => {
                    let at = |a: f64| {
                        let (sn, cs) = fmath::sincosd(a);
                        mx([c[0] + r * cs, c[1] + r * sn])
                    };
                    assert_eq!((*start, *end), (at(*a0), at(*a1)), "{what}");
                    let rad = |q: Point2| dist(q, *centre);
                    assert!(
                        near(rad(*start), *r, 1e-12 * (r + c[0].abs() + c[1].abs())),
                        "{what}"
                    );
                }
            }
        }
        (Shape::Path { verts, closed }, Geometry::Path(path)) => {
            assert_eq!(path.closed, *closed, "{what}");
            let n = verts.len();
            assert_eq!(
                path.segments.len(),
                if *closed { n } else { n - 1 },
                "{what}"
            );
            for (k, seg) in path.segments.iter().enumerate() {
                let (p0, b) = verts[k];
                let p1 = verts[(k + 1) % n].0;
                let (p0, p1) = (mx(p0), mx(p1));
                if b == 0.0 {
                    assert_eq!(*seg, Segment::line(p0, p1), "{what}: edge {k}");
                    continue;
                }
                let Segment::Arc {
                    centre,
                    start,
                    end,
                    sense: s,
                } = *seg
                else {
                    panic!("{what}: edge {k} {seg:?}")
                };
                assert_eq!((start, end), (p0, p1), "{what}: ends as given");
                // Mirroring reverses the sense.
                assert_eq!(s == Sense::Forward, (b > 0.0) != x.down, "{what}: sense");
                let chord = dist(p0, p1);
                let radius = chord * (1.0 + b * b) / (4.0 * b.abs());
                let scale = radius.max(chord) + p0.x.abs() + p0.y.abs();
                assert!(
                    near(dist(start, centre), radius, 1e-10 * scale),
                    "{what}: radius"
                );
                assert!(
                    near(dist(end, centre), radius, 1e-10 * scale),
                    "{what}: radius"
                );
                let (va, vb) = (
                    (start.x - centre.x, start.y - centre.y),
                    (end.x - centre.x, end.y - centre.y),
                );
                let sweep = if s == Sense::Forward {
                    ccw(va, vb)
                } else {
                    ccw(vb, va)
                };
                let tol = 1e-12 + 1e-15 * scale / chord;
                assert!(
                    near(sweep, 4.0 * fmath::atan(b.abs()), tol),
                    "{what}: b {b}: sweep {sweep}"
                );
            }
        }
        (
            Shape::Ellipse {
                c,
                major,
                ratio,
                start,
                end,
            },
            Geometry::Ellipse(a),
        ) => {
            assert_eq!(
                (a.centre(), a.major().x, a.major().y, a.ratio()),
                (p2(*c), major[0], major[1], *ratio),
                "{what}"
            );
            let want = (end - start).rem_euclid(TAU);
            let want = if want == 0.0 { TAU } else { want };
            assert!(near(a.sweep(), want, 1e-12), "{what}: sweep");
            if end - start == TAU {
                assert_eq!(a.sweep(), TAU, "{what}");
            }
            let s = if x.down { -1.0 } else { 1.0 };
            for k in 0..=8 {
                let t = start + (end - start) * f64::from(k) / 8.0;
                let (sn, cs) = fmath::sin_cos(t);
                let q = Point2::new(
                    c[0] + major[0] * cs - s * ratio * major[1] * sn,
                    c[1] + major[1] * cs + s * ratio * major[0] * sn,
                );
                let got = a.point(s * t);
                assert!(
                    dist(q, got) <= 1e-12 * (1.0 + fmath::hypot(major[0], major[1])),
                    "{what}: t {t}"
                );
            }
        }
        (
            Shape::Spline {
                knots,
                ctrl,
                weights,
                ..
            },
            Geometry::Spline(sp),
        ) => {
            assert_eq!(sp.source, SplineSource::Control, "{what}");
            assert_eq!(sp.curve.knots(), &knots[..], "{what}");
            assert_eq!(sp.curve.points(), &ctrl[..], "{what}");
            assert_eq!(sp.curve.weights(), weights.as_deref(), "{what}");
        }
        (Shape::FitSpline { fit, .. }, Geometry::Spline(sp)) => {
            assert_eq!(sp.source, SplineSource::FitPoints, "{what}");
            let ts = parameters(fit, Param::ChordLength).unwrap();
            for (k, u) in ts.iter().enumerate() {
                let q = sp.curve.point(*u, Approach::Below).unwrap();
                assert!(
                    near(q[0], fit[k][0], 1e-9) && near(q[1], fit[k][1], 1e-9),
                    "{what}: fit {k}"
                );
            }
        }
        (s, g) => panic!("{what}: {s:?} read as {g:?}"),
    }
}

fn reason_name(r: &scx_dxf::SkipReason) -> String {
    let s = format!("{r:?}");
    s.chars().take_while(|c| c.is_alphanumeric()).collect()
}

fn check_ok(case: &Case, d: &Drawing, form: &str) {
    let what = format!("{} [{form}]", case.name);
    let Outcome::Drawing {
        units,
        entities,
        skipped,
        names,
        expanded,
        counts,
    } = &case.outcome
    else {
        unreachable!()
    };
    check_units(d, *units, &what);
    if expanded.is_none() && names.is_empty() {
        assert_eq!(d.entities.len(), entities.len(), "{what}");
    }
    for (e, x) in d.entities.iter().zip(entities) {
        check_entity(d, e, x, &what);
    }
    let got: Vec<(String, String)> = d
        .skipped
        .iter()
        .map(|s| {
            (
                String::from_utf8_lossy(&s.kind.0).into_owned(),
                reason_name(&s.reason),
            )
        })
        .collect();
    assert_eq!(&got, skipped, "{what}: skipped");
    for (bytes, decoded) in names {
        let layer = &d.layer(d.entities[0].layer).unwrap();
        assert_eq!(&layer.0, bytes, "{what}");
        assert_eq!(&d.decode(layer).unwrap(), decoded, "{what}");
    }
    if let Some(lines) = expanded {
        let x = d.expand(&mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(x.refused.is_empty(), "{what}");
        assert_eq!(x.entities.len(), lines.len(), "{what}");
        for (e, l) in x.entities.iter().zip(lines) {
            let Geometry::Segment(Segment::Line { start, end }) = e.geometry else {
                panic!("{what}")
            };
            assert_eq!(
                [[start.x, start.y], [end.x, end.y]],
                l.ends,
                "{what}: exact composition"
            );
            assert_eq!(e.elevation, l.z, "{what}");
        }
        let (blocks, n) = counts.unwrap();
        assert_eq!((d.blocks.len(), x.entities.len()), (blocks, n), "{what}");
    }
}

fn run_case(case: &Case) {
    for (form, bytes) in [
        ("ascii", case.ascii()),
        ("binary", case.binary_wide()),
        ("binary narrow", case.binary_narrow()),
    ] {
        let got = read(&bytes, &mut Budget::unlimited(), &Stop::new());
        match (&case.outcome, got) {
            (Outcome::Drawing { .. }, Ok(d)) => check_ok(case, &d, form),
            (Outcome::Error(want), Err(e)) => {
                assert_eq!(&cause_name(&e), want, "{} [{form}]", case.name)
            }
            (o, g) => panic!(
                "{} [{form}]: wanted {o:?}, got {:?}",
                case.name,
                g.map(|d| d.entities.len())
            ),
        }
    }
}

#[test]
fn the_corpus_reads_to_its_truth_in_all_three_forms() {
    let cases = corpus(0xD5, 60, 25);
    assert!(cases.len() > 200, "{}", cases.len());
    for c in &cases {
        run_case(c);
    }
}

#[test]
fn other_seeds_read_to_their_truth() {
    for seed in [1_u64, 2, 3, 0xFFFF, 0xDEAD_BEEF] {
        for c in corpus(seed, 10, 40) {
            run_case(&c);
        }
    }
}

#[test]
fn generation_is_deterministic_and_covers_every_kind() {
    assert_eq!(corpus(7, 5, 10), corpus(7, 5, 10));
    assert_ne!(corpus(7, 5, 10), corpus(8, 5, 10));
    let all = corpus(0xD5, 60, 25);
    let mut seen = std::collections::BTreeSet::new();
    for c in &all {
        if let Outcome::Drawing { entities, .. } = &c.outcome {
            for e in entities {
                seen.insert(match &e.shape {
                    Shape::Point { .. } => "point",
                    Shape::Line { .. } => "line",
                    Shape::Circle { .. } => "circle",
                    Shape::Arc { .. } => "arc",
                    Shape::Path { verts, .. } if verts.len() % 2 == 0 => "lwpolyline",
                    Shape::Path { .. } => "polyline",
                    Shape::Ellipse { .. } => "ellipse",
                    Shape::Spline { weights: None, .. } => "spline",
                    Shape::Spline { .. } => "rational spline",
                    Shape::FitSpline { .. } => "fit spline",
                });
            }
        }
    }
    assert_eq!(seen.len(), 10, "{seen:?}");
    // Units, extrusions and large bulges are all there.
    assert!(all.iter().filter(|c| c.name.starts_with("units")).count() >= 28);
    let down = |c: &Case| matches!(&c.outcome, Outcome::Drawing { entities, .. } if entities.iter().any(|e| e.down));
    assert!(all.iter().any(down));
    assert!(all.iter().any(|c| matches!(&c.outcome, Outcome::Drawing { entities, .. } if entities.iter().any(|e| matches!(&e.shape, Shape::Path { verts, .. } if verts.iter().any(|v| v.1.abs() > 1.0))))));
}

#[test]
#[ignore = "a measurement"]
#[allow(clippy::disallowed_types)] // a wall-clock measurement, never run by the gates
fn corpus_timings() {
    let tm = std::time::Instant::now();
    let cases = corpus(0xD5, 60, 25);
    let generated = tm.elapsed();
    let files: Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> = cases
        .iter()
        .map(|c| (c.ascii(), c.binary_wide(), c.binary_narrow()))
        .collect();
    let write = tm.elapsed() - generated;
    let bytes: usize = files
        .iter()
        .map(|f| f.0.len() + f.1.len() + f.2.len())
        .sum();
    let tm = std::time::Instant::now();
    for c in &cases {
        run_case(c);
    }
    println!(
        "{} cases, {} bytes in 3 forms: generate {:.1} ms, write {:.1} ms, read and check (3 forms) {:.1} ms",
        cases.len(),
        bytes,
        generated.as_secs_f64() * 1e3,
        write.as_secs_f64() * 1e3,
        tm.elapsed().as_secs_f64() * 1e3
    );
    for n in [10_000, 100_000] {
        let tm = std::time::Instant::now();
        let g = scx_testkit::dxf::large(5, n);
        let generated = tm.elapsed();
        let a = scx_testkit::dxf::ascii(&g);
        let b = scx_testkit::dxf::binary(&g, true);
        let wr = tm.elapsed() - generated;
        for (name, bytes) in [("ascii", &a), ("binary", &b)] {
            let tr = std::time::Instant::now();
            let d = read(bytes, &mut Budget::unlimited(), &Stop::new()).unwrap();
            println!(
                "{n} entities {name}: {} bytes, read {:.1} ms ({} read), generate {:.1} ms, write {:.1} ms",
                bytes.len(),
                tr.elapsed().as_secs_f64() * 1e3,
                d.entities.len(),
                generated.as_secs_f64() * 1e3,
                wr.as_secs_f64() * 1e3
            );
        }
    }
}

// ---- DX10: the file model, and read(write(p)) through the corpus truth ----------------------

use scx_base::hash::Rng;
use scx_dxf::{FileModel, Version, WriteOptions, write_shapes};
use scx_planar::{PathShape, Vertex};
use scx_testkit::dxf::{
    R12_STRUCTURE, R2000_STRUCTURE, check_structure, entity, entity_groups, pairs,
};

fn shape_of(x: &Expect) -> Option<PathShape> {
    Some(match &x.shape {
        Shape::Line { a, b } => PathShape::Line(p2(*a), p2(*b)),
        Shape::Circle { c, r } => PathShape::Circle { c: p2(*c), r: *r },
        Shape::Arc { c, r, a0, a1, .. } => PathShape::Arc {
            c: p2(*c),
            r: *r,
            a0: *a0,
            a1: *a1,
        },
        Shape::Path { verts, closed } => PathShape::BulgedPolyline {
            vertices: verts
                .iter()
                .map(|(p, b)| Vertex {
                    at: p2(*p),
                    bulge: *b,
                })
                .collect(),
            closed: *closed,
        },
        Shape::Ellipse {
            c,
            major,
            ratio,
            start,
            end,
        } => PathShape::Ellipse {
            c: p2(*c),
            major: scx_num::vector2d::Vec2::new(major[0], major[1]),
            ratio: *ratio,
            t0: *start,
            t1: *end,
        },
        Shape::Spline {
            degree,
            knots,
            ctrl,
            weights,
        } => PathShape::Spline {
            degree: *degree as u8,
            knots: knots.clone(),
            ctrl: ctrl.iter().map(|c| p2(*c)).collect(),
            weights: weights.clone(),
        },
        _ => return None,
    })
}

/// A random entity of the kinds the writer writes, at height 0 with no thickness, up, on one layer.
fn plain(rng: &mut Rng, kind: usize) -> Expect {
    let mut e = entity(rng, kind);
    e.z = 0.0;
    e.thickness = 0.0;
    e.down = false;
    e.layer = "Walls".into();
    e
}

fn parsed(p: &[(i32, String)]) -> Vec<(i32, String)> {
    // Reals compare as numbers: the writer's `1.0E-7` is the testkit's `1e-7`.
    p.iter()
        .map(|(c, v)| match (c, v.parse::<f64>()) {
            (0 | 1 | 2 | 3 | 8 | 100, _) | (_, Err(_)) => (*c, v.clone()),
            (_, Ok(x)) => (*c, format!("{:?}", x.to_bits())),
        })
        .collect()
}

#[test]
fn a_written_file_reads_back_to_the_corpus_truth_in_both_versions() {
    let mut rng = Rng::new(0xD10);
    for version in [Version::R12, Version::R2000] {
        for round in 0..40 {
            let kinds: &[usize] = if version == Version::R12 {
                &[1, 2, 3, 4, 5]
            } else {
                &[1, 2, 3, 4, 5, 6, 7]
            };
            let want: Vec<Expect> = (0..8)
                .map(|k| plain(&mut rng, kinds[(round + k) % kinds.len()]))
                .collect();
            let shapes: Vec<PathShape> = want.iter().filter_map(shape_of).collect();
            let opts = WriteOptions {
                version,
                layer: "Walls",
                ..WriteOptions::default()
            };
            let w = write_shapes(&shapes, &opts).unwrap();
            let d = read(w.text.as_bytes(), &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(d.entities.len(), want.len());
            for (e, x) in d.entities.iter().zip(&want) {
                check_entity(&d, e, x, &format!("{version:?} round {round}"));
            }
            // Beside the geometry, the groups: a line, circle or arc is the corpus's groups.
            let ps = pairs(&w.text);
            let at = ps
                .windows(2)
                .position(|q| q[0] == (0, "SECTION".into()) && q[1] == (2, "ENTITIES".into()))
                .unwrap();
            let body: Vec<(i32, String)> = ps[at + 2..]
                .iter()
                .take_while(|x| **x != (0, "ENDSEC".to_string()))
                .filter(|(c, _)| !matches!(c, 5 | 330) && !(version == Version::R2000 && *c == 100))
                .cloned()
                .collect();
            let simple: Vec<&Expect> = want.iter().collect();
            if simple.iter().all(|x| {
                matches!(
                    x.shape,
                    Shape::Line { .. } | Shape::Circle { .. } | Shape::Arc { .. }
                )
            }) {
                let truth: Vec<(i32, String)> = want
                    .iter()
                    .flat_map(entity_groups)
                    .map(|(c, v)| match v {
                        scx_testkit::dxf::V::T(t) => (c, String::from_utf8(t).unwrap()),
                        scx_testkit::dxf::V::I(n) => (c, n.to_string()),
                        scx_testkit::dxf::V::R(x) => (c, format!("{x:?}")),
                    })
                    .collect();
                assert_eq!(parsed(&body), parsed(&truth));
            }
        }
    }
}

#[test]
fn the_written_file_has_the_structure_the_reference_lists() {
    let shape = [PathShape::Line(p2([0.0, 0.0]), p2([1.0, 1.0]))];
    for (layer, units) in [("0", 0), ("Walls", 4), ("A-B C", 1), ("walls", 24)] {
        let u = Units::from_code(units);
        let o = WriteOptions {
            version: Version::R2000,
            layer,
            units: u,
            ..WriteOptions::default()
        };
        let w = write_shapes(&shape, &o).unwrap();
        check_structure(&w.text, &R2000_STRUCTURE, &[layer], units)
            .unwrap_or_else(|e| panic!("R2000 {layer}: {e}"));
        let o = WriteOptions {
            version: Version::R12,
            layer,
            units: u,
            ..o
        };
        let w = write_shapes(&shape, &o).unwrap();
        check_structure(&w.text, &R12_STRUCTURE, &[layer], units)
            .unwrap_or_else(|e| panic!("R12 {layer}: {e}"));
        // And the reader reads the whole thing: the units, the entity, the blocks.
        let d = read(w.text.as_bytes(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(d.units, u);
        assert_eq!(d.entities.len(), 1);
    }
    // R2000 through DX2's reader: the two blocks, the header's version and units.
    let w = write_shapes(
        &shape,
        &WriteOptions {
            units: Units::from_code(6),
            ..WriteOptions::default()
        },
    )
    .unwrap();
    let d = read(w.text.as_bytes(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(d.version.as_ref().unwrap().0, b"AC1015");
    assert!(d.blocks.find(b"*Model_Space").is_some() && d.blocks.find(b"*Paper_Space").is_some());
    assert_eq!(d.units, Units::from_code(6));
    // The structure checker has teeth: a handle twice, a dangling owner, a missing record.
    let text = &w.text;
    for (from, to) in [
        ("  5\n100\n", "  5\n20\n"),
        ("330\n1F\n", "330\n7777\n"),
        ("ByLayer", "ByLayr"),
        ("*Paper_Space\n", "*Paper_Spaces\n"),
    ] {
        let bad = text.replacen(from, to, 1);
        assert_ne!(&bad, text, "{from}");
        assert!(
            check_structure(&bad, &R2000_STRUCTURE, &["0"], 6).is_err(),
            "{from}"
        );
    }
    // The bare form is DX4's: no tables, no blocks, no objects.
    let bare = write_shapes(
        &shape,
        &WriteOptions {
            file: FileModel::Entities,
            ..WriteOptions::default()
        },
    )
    .unwrap();
    assert!(check_structure(&bare.text, &R2000_STRUCTURE, &["0"], 0).is_err());
    assert!(bare.text.len() < w.text.len() / 5);
}
