// Written for solidcorex. Apache-2.0.
//! The model's JSON form: a model holding every kind of every enum comes back the same
//! value and writes the same text again; numbers are laid out as `serde_json` lays them
//! out; hostile text is refused naming where and why; a model
//! holding a number JSON cannot hold is refused naming where.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_cadir_model::json::{FORMAT, MAX_DEPTH, ReadCause, ReadError, WriteError, read, write};
use scx_cadir_model::{
    Body, BodyKind, Boundary, Coedge, Curve, CurveCarrier, Edge, EdgeCarrier, Face, FaceLoops,
    Frame, LengthUnit, Loop, Model, NurbsCurve, NurbsPcurve, NurbsSurface, Pcurve, Placement,
    Region, Sense, Shell, Surface, SurfaceCarrier, Vertex,
};

fn frame(o: f64) -> Frame {
    Frame {
        origin: [o, -0.0, 1e-7],
        axis: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
    }
}

fn placement() -> Placement {
    Placement {
        rows: [
            [1.0, 0.0, 0.0, 0.1],
            [0.0, 1.0, 0.0, -2.5e-12],
            [0.0, 0.0, 1.0, 1e300],
        ],
    }
}

/// A model with every variant of every enum, every optional field both ways, awkward numbers
/// (`-0.0`, the smallest subnormal, `f64::MAX`, a third) and awkward strings.
fn every_kind() -> Model {
    let curves = vec![
        CurveCarrier::Line {
            origin: [0.0, 0.0, 0.0],
            direction: [1.0 / 3.0, 0.0, 0.0],
        },
        CurveCarrier::Circle {
            frame: frame(1.0),
            radius: 2.0,
        },
        CurveCarrier::Ellipse {
            frame: frame(2.0),
            major: 3.0,
            minor: 1.5,
        },
        CurveCarrier::Parabola {
            frame: frame(3.0),
            focal: 0.25,
        },
        CurveCarrier::Hyperbola {
            frame: frame(4.0),
            major: 1.0,
            minor: 2.0,
        },
        CurveCarrier::Nurbs(NurbsCurve {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points: vec![[0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
            weights: Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
            periodic: false,
        }),
        CurveCarrier::Nurbs(NurbsCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![[5e-324, 0.0, 0.0], [f64::MAX, 0.0, 0.0]],
            weights: None,
            periodic: true,
        }),
        CurveCarrier::Polyline {
            points: vec![[0.0; 3], [1.0, 2.0, 3.0]],
        },
        CurveCarrier::Degenerate {
            point: [-0.0, 0.0, 7.0],
        },
        CurveCarrier::Placed {
            basis: "c0".into(),
            placement: placement(),
        },
        CurveCarrier::Other {
            kind: "OFFSET_CURVE_3D".into(),
        },
    ];
    let surfaces = vec![
        SurfaceCarrier::Plane { frame: frame(0.0) },
        SurfaceCarrier::Cylinder {
            frame: frame(0.0),
            radius: 2.0,
        },
        SurfaceCarrier::Cone {
            frame: frame(0.0),
            radius: 1.0,
            half_angle: core::f64::consts::FRAC_PI_6,
        },
        SurfaceCarrier::Sphere {
            frame: frame(0.0),
            radius: 3.0,
        },
        SurfaceCarrier::Torus {
            frame: frame(0.0),
            major: 5.0,
            minor: 1.0,
        },
        SurfaceCarrier::Nurbs(NurbsSurface {
            u_degree: 1,
            v_degree: 1,
            u_knots: vec![0.0, 0.0, 1.0, 1.0],
            v_knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![
                vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.1]],
            ],
            weights: Some(vec![vec![1.0, 2.0], vec![0.5, 1.0]]),
            u_periodic: false,
            v_periodic: true,
        }),
        SurfaceCarrier::Nurbs(NurbsSurface {
            u_degree: 1,
            v_degree: 1,
            u_knots: vec![0.0, 0.0, 1.0, 1.0],
            v_knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![vec![[0.0; 3], [0.0; 3]], vec![[0.0; 3], [0.0; 3]]],
            weights: None,
            u_periodic: true,
            v_periodic: false,
        }),
        SurfaceCarrier::Extrusion {
            profile: "c1".into(),
            vector: [0.0, 0.0, 10.0],
        },
        SurfaceCarrier::Revolution {
            profile: "c2".into(),
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
        },
        SurfaceCarrier::Placed {
            basis: "s0".into(),
            placement: placement(),
        },
        SurfaceCarrier::Other {
            kind: "RECTANGULAR_TRIMMED_SURFACE".into(),
        },
    ];
    let pcurves = vec![
        None,
        Some(Pcurve::Line {
            origin: [0.0, 1.0],
            direction: [1.0, 0.0],
        }),
        Some(Pcurve::Circle {
            centre: [0.5, 0.5],
            x: [1.0, 0.0],
            radius: 0.25,
            sense: Sense::Reversed,
        }),
        Some(Pcurve::Ellipse {
            centre: [0.0, 0.0],
            x: [0.0, 1.0],
            major: 2.0,
            minor: 1.0,
            sense: Sense::Forward,
        }),
        Some(Pcurve::Nurbs(NurbsPcurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![[0.0, 0.0], [1.0, 1.0]],
            weights: None,
        })),
        Some(Pcurve::Nurbs(NurbsPcurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![[0.0, 0.0], [1.0, 1.0]],
            weights: Some(vec![1.0, 3.0]),
        })),
    ];
    let edge_carriers = vec![
        EdgeCarrier::Free,
        EdgeCarrier::Endpoints([0.0, 1.0]),
        EdgeCarrier::Curve("c0".into()),
        EdgeCarrier::Bounded {
            curve: "c1".into(),
            interval: [-0.5, core::f64::consts::TAU],
        },
    ];
    Model {
        units: LengthUnit::Other {
            name: "thou \"mil\"\\".into(),
            millimetres: 0.0254,
        },
        tolerance: Some(1e-6),
        description: vec![
            "line one".into(),
            "tab\there, new\nline, bell \u{7}, nul \u{0}, del \u{7f}".into(),
            "UTF-8: µm, ⌀, 🦀".into(),
            String::new(),
        ],
        bodies: vec![
            Body {
                id: "b0".into(),
                name: Some("Block".into()),
                kind: BodyKind::Solid,
                regions: vec!["r0".into()],
                placement: Some(placement()),
            },
            Body {
                id: "b1".into(),
                name: None,
                kind: BodyKind::Sheet,
                regions: vec![],
                placement: None,
            },
            Body {
                id: "b2".into(),
                name: None,
                kind: BodyKind::Wire,
                regions: vec![],
                placement: None,
            },
            Body {
                id: "b3".into(),
                name: None,
                kind: BodyKind::General,
                regions: vec![],
                placement: None,
            },
        ],
        regions: vec![Region {
            id: "r0".into(),
            body: "b0".into(),
            shells: vec!["sh0".into()],
        }],
        shells: vec![Shell {
            id: "sh0".into(),
            region: "r0".into(),
            faces: vec!["f0".into(), "f1".into()],
            wire_edges: vec!["e0".into()],
            free_vertices: vec!["v0".into()],
        }],
        faces: vec![
            Face {
                id: "f0".into(),
                shell: "sh0".into(),
                surface: "s0".into(),
                sense: Sense::Forward,
                loops: FaceLoops::Unspecified(vec!["l0".into()]),
                tolerance: None,
            },
            Face {
                id: "f1".into(),
                shell: "sh0".into(),
                surface: "s1".into(),
                sense: Sense::Reversed,
                loops: FaceLoops::Classified {
                    outer: "l1".into(),
                    inner: vec!["l2".into()],
                },
                tolerance: Some(2e-5),
            },
        ],
        loops: vec![
            Loop {
                id: "l0".into(),
                face: "f0".into(),
                boundary: Boundary::Vertex("v0".into()),
            },
            Loop {
                id: "l1".into(),
                face: "f1".into(),
                boundary: Boundary::Ring(vec!["ce0".into(), "ce1".into()]),
            },
        ],
        coedges: pcurves
            .into_iter()
            .enumerate()
            .map(|(i, pcurve)| Coedge {
                id: format!("ce{i}"),
                owner_loop: "l1".into(),
                edge: format!("e{}", i % 4),
                sense: if i % 2 == 0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                pcurve,
            })
            .collect(),
        edges: edge_carriers
            .into_iter()
            .enumerate()
            .map(|(i, carrier)| Edge {
                id: format!("e{i}"),
                carrier,
                start: "v0".into(),
                end: "v1".into(),
                tolerance: (i % 2 == 0).then_some(1e-4),
            })
            .collect(),
        vertices: vec![
            Vertex {
                id: "v0".into(),
                point: [0.0, -0.0, 123456789.125],
                tolerance: None,
            },
            Vertex {
                id: "v1".into(),
                point: [0.1, 0.2, 0.30000000000000004],
                tolerance: Some(1e-5),
            },
        ],
        curves: curves
            .into_iter()
            .enumerate()
            .map(|(i, carrier)| Curve {
                id: format!("c{i}"),
                carrier,
            })
            .collect(),
        sources: vec![],
        surfaces: surfaces
            .into_iter()
            .enumerate()
            .map(|(i, carrier)| Surface {
                id: format!("s{i}"),
                carrier,
            })
            .collect(),
    }
}

/// The model with only its units changed.
fn with_units(units: LengthUnit) -> Model {
    Model {
        units,
        tolerance: None,
        description: vec![],
        bodies: vec![],
        regions: vec![],
        shells: vec![],
        faces: vec![],
        loops: vec![],
        coedges: vec![],
        edges: vec![],
        vertices: vec![],
        curves: vec![],
        surfaces: vec![],
        sources: vec![],
    }
}

/// The text of `m`, read back to `m` and written to the same text.
fn round_trip(m: &Model) -> String {
    let text = write(m).unwrap();
    let back = read(&text).unwrap();
    assert_eq!(&back, m);
    assert_eq!(write(&back).unwrap(), text, "the text is not stable");
    text
}

#[test]
fn a_model_of_every_kind_comes_back_the_same_and_writes_the_same_text() {
    let m = every_kind();
    let text = round_trip(&m);
    assert!(text.starts_with(&format!("{{\"format\":\"{FORMAT}\",\"units\":")));
    // `-0.0` keeps its sign (`==` cannot tell it from `0.0`; the stable text above can).
    let back = read(&text).unwrap();
    assert!(back.vertices[0].point[1].is_sign_negative());
    assert_eq!(back.curves[6].carrier, m.curves[6].carrier);
    for u in [
        LengthUnit::Millimetre,
        LengthUnit::Centimetre,
        LengthUnit::Metre,
        LengthUnit::Inch,
        LengthUnit::Foot,
    ] {
        round_trip(&with_units(u));
    }
}

#[test]
fn the_form_names_fields_and_kinds_as_the_types_do() {
    let mut m = with_units(LengthUnit::Millimetre);
    m.edges.push(Edge {
        id: "e".into(),
        carrier: EdgeCarrier::Bounded {
            curve: "c".into(),
            interval: [0.0, 2.5],
        },
        start: "a".into(),
        end: "b".into(),
        tolerance: None,
    });
    m.curves.push(Curve {
        id: "c".into(),
        carrier: CurveCarrier::Line {
            origin: [0.0, 0.0, 0.0],
            direction: [1.0, 0.0, 0.0],
        },
    });
    assert_eq!(
        round_trip(&m),
        concat!(
            r#"{"format":"scx-cadir-model/1","units":"millimetre","tolerance":null,"#,
            r#""description":[],"bodies":[],"regions":[],"shells":[],"faces":[],"loops":[],"#,
            r#""coedges":[],"edges":[{"id":"e","carrier":{"bounded":{"curve":"c","interval":"#,
            r#"[0.0,2.5]}},"start":"a","end":"b","tolerance":null}],"vertices":[],"#,
            r#""curves":[{"id":"c","carrier":{"line":{"origin":[0.0,0.0,0.0],"#,
            r#""direction":[1.0,0.0,0.0]}}}],"surfaces":[]}"#,
        )
    );
}

/// The shortest decimal that reads back, laid out as `serde_json` (ryu) lays it out.
#[test]
fn numbers_are_written_as_serde_json_writes_them() {
    let cases: [(f64, &str); 16] = [
        (0.0, "0.0"),
        (-0.0, "-0.0"),
        (1.0, "1.0"),
        (-2.5, "-2.5"),
        (0.1, "0.1"),
        (1.0 / 3.0, "0.3333333333333333"),
        (123456789.125, "123456789.125"),
        (1e15, "1000000000000000.0"),
        (1e16, "1e16"),
        (1.5e16, "1.5e16"),
        (1.2345678901234568e17, "1.2345678901234568e17"),
        (1e-5, "0.00001"),
        (1.25e-5, "0.0000125"),
        (1e-6, "1e-6"),
        (5e-324, "5e-324"),
        (f64::MAX, "1.7976931348623157e308"),
    ];
    for (v, want) in cases {
        let mut m = with_units(LengthUnit::Millimetre);
        m.tolerance = Some(v);
        let text = round_trip(&m);
        let got = text
            .split("\"tolerance\":")
            .nth(1)
            .and_then(|t| t.split(',').next())
            .unwrap();
        assert_eq!(got, want, "{v:e}");
        assert_eq!(
            read(&text).unwrap().tolerance.unwrap().to_bits(),
            v.to_bits()
        );
    }
}

#[test]
fn a_number_json_cannot_hold_is_refused_naming_where() {
    let mut m = every_kind();
    m.vertices[1].point[2] = f64::NAN;
    match write(&m) {
        Err(WriteError::NotFinite { at, value }) => {
            assert_eq!(at, "vertices[1].point[2]");
            assert!(value.is_nan());
        }
        other => panic!("{other:?}"),
    }
    let mut m = every_kind();
    if let SurfaceCarrier::Nurbs(n) = &mut m.surfaces[5].carrier {
        n.weights.as_mut().unwrap()[1][0] = f64::INFINITY;
    }
    let e = write(&m).unwrap_err();
    assert_eq!(
        e,
        WriteError::NotFinite {
            at: "surfaces[5].carrier.nurbs.weights[1][0]".into(),
            value: f64::INFINITY
        }
    );
}

fn refused(text: &str) -> ReadError {
    read(text).unwrap_err()
}

#[test]
fn text_with_space_and_keys_in_another_order_reads_and_unknown_keys_are_ignored() {
    let text = format!(
        " {{ \"surfaces\" : [ ] , \"curves\":[],\"vertices\":[],\"edges\":[],\"coedges\":[],\
         \"loops\":[],\"faces\":[],\"shells\":[],\"regions\":[],\"bodies\":[],\
         \"description\":[\"a\\u00b5\\ud83e\\udd80\\/\"],\"units\":\"inch\",\"later\":{{\"x\":[1,2]}},\
         \"format\":\"{FORMAT}\" }}\n"
    );
    let m = read(&text).unwrap();
    assert_eq!(m.units, LengthUnit::Inch);
    assert_eq!(m.tolerance, None, "a missing optional field is None");
    assert_eq!(m.description, vec!["aµ🦀/".to_string()]);
}

#[test]
fn a_repeated_key_names_the_byte_of_its_second_opening_quote() {
    // Both vertices have an id. The description before them contains multibyte UTF-8.
    let good = round_trip(&every_kind());
    for id in ["v0", "v1"] {
        let first = format!(r#""id":"{id}""#);
        for second in [r#""id":"extra""#, r#""\u0069d":"extra""#] {
            let bad = good.replacen(&first, &format!("{first},\n  {second}"), 1);
            let offset = bad.find(second).unwrap();
            let err = refused(&bad);
            assert_eq!(err.cause, ReadCause::DuplicateKey("id".into()));
            assert_eq!(err.at, format!("byte {offset}"));
            assert_eq!(
                err.to_string(),
                format!("byte {offset}: the key `id` is given twice")
            );
        }
    }

    // The outer key does not count towards the inner object's two occurrences.
    let nested = r#"{"π":1,"inner":{"π":2, "\u03c0":3}}"#;
    let err = refused(nested);
    assert_eq!(err.cause, ReadCause::DuplicateKey("π".into()));
    let offset = nested.find(r#""\u03c0""#).unwrap();
    assert_eq!(err.at, format!("byte {offset}"));
}

/// An object of any length has each key once: the second of two alike is named by its byte,
/// wherever the first stands, and an object of as many keys, none alike, reads (unknown keys are
/// ignored). A key of an object inside, or beside it, is none of its own. Three hundred thousand
/// keys take a moment, not the hundreds of times longer that comparing each two took.
#[test]
fn a_repeated_key_is_found_among_any_number() {
    let whole = write(&with_units(LengthUnit::Millimetre)).unwrap();
    let rest = whole.trim_start().strip_prefix('{').unwrap();
    for n in [1, 2, 30, 31, 32, 33, 34, 100, 300_000] {
        let mut text = String::from("{");
        for k in 0..n {
            // an object inside with the same keys as the one around it
            if k == n / 2 {
                text += "\"inside\":{\"k0\":0,\"k1\":[{\"k0\":1}]},";
            }
            text += &format!("\"k{k}\":{k},");
        }
        read(&format!("{text}{rest}")).unwrap_or_else(|e| panic!("{n} keys: {e:?}"));
        for again in [0, n / 2, n - 1] {
            let err = refused(&format!("{text}\"k{again}\":0,{rest}"));
            assert_eq!(
                err.cause,
                ReadCause::DuplicateKey(format!("k{again}")),
                "{n}"
            );
            assert_eq!(err.at, format!("byte {}", text.len()), "{n} keys, k{again}");
        }
    }
}

#[test]
fn hostile_text_is_refused_naming_where_and_why() {
    let good = write(&every_kind()).unwrap();

    // Not JSON.
    for bad in [
        "",
        "{",
        "{\"format\" \"x\"}",
        "[1,]",
        "01",
        "1.",
        "\"\\x\"",
        "\"\\ud800\"",
        "\"tab\there\"",
        "nul",
    ] {
        assert!(
            matches!(refused(bad).cause, ReadCause::Syntax { .. }),
            "{bad:?}: {:?}",
            refused(bad)
        );
    }
    assert!(matches!(
        refused(&format!("{good} x")).cause,
        ReadCause::Syntax { .. }
    ));

    // Nested too deep, without exhausting the stack.
    let deep = format!("{}{}", "[".repeat(100_000), "]".repeat(100_000));
    assert_eq!(
        refused(&deep).cause,
        ReadCause::TooDeep { offset: MAX_DEPTH }
    );

    // Not this form.
    assert_eq!(refused("[]").cause, ReadCause::Expected("an object"));
    assert_eq!(refused("{}").cause, ReadCause::Format(None));
    assert_eq!(
        refused(&good.replace(FORMAT, "scx-cadir-model/3")).cause,
        ReadCause::Format(Some("scx-cadir-model/3".into()))
    );
    let root = refused(r#"{"format":"x","format":"x"}"#);
    assert_eq!(root.cause, ReadCause::DuplicateKey("format".into()));
    assert_eq!(root.at, "byte 14");

    // A required field missing, of the wrong kind, of a kind the form lacks, of the wrong length.
    let e = refused(&good.replacen("\"owner_loop\":", "\"owner\":", 1));
    assert_eq!(
        (e.at.as_str(), e.cause),
        ("coedges[0]", ReadCause::Missing("owner_loop"))
    );
    let e = refused(&good.replacen("\"sense\":\"reversed\"", "\"sense\":\"backwards\"", 1));
    assert_eq!(
        (e.at.as_str(), e.cause),
        (
            "faces[1].sense",
            ReadCause::UnknownVariant("backwards".into())
        )
    );
    let e = refused(&good.replacen("{\"torus\":", "{\"doughnut\":", 1));
    assert_eq!(
        (e.at.as_str(), e.cause),
        (
            "surfaces[4].carrier.doughnut",
            ReadCause::UnknownVariant("doughnut".into())
        )
    );
    let e = refused(&good.replacen(
        "\"point\":[0.0,-0.0,123456789.125]",
        "\"point\":[0.0,-0.0]",
        1,
    ));
    assert_eq!(
        (e.at.as_str(), e.cause),
        (
            "vertices[0].point",
            ReadCause::Length {
                expected: 3,
                found: 2
            }
        )
    );
    let e = refused(&good.replacen("\"degree\":2", "\"degree\":2.0", 1));
    assert_eq!(e.at, "curves[5].carrier.nurbs.degree");
    let e = refused(&good.replacen("\"degree\":2", "\"degree\":-2", 1));
    assert_eq!(e.at, "curves[5].carrier.nurbs.degree");
    let e = refused(&good.replacen("\"radius\":2.0", "\"radius\":\"2\"", 1));
    assert_eq!(
        (e.at.as_str(), e.cause),
        (
            "curves[1].carrier.circle.radius",
            ReadCause::Expected("a number")
        )
    );
    let e = refused(&good.replacen("123456789.125", "1e400", 1));
    assert_eq!(
        (e.at.as_str(), e.cause),
        (
            "vertices[0].point[2]",
            ReadCause::OutOfRange("1e400".into())
        )
    );
    let e = refused(&good.replacen("\"kind\":\"solid\"", "\"kind\":3", 1));
    assert_eq!(e.at, "bodies[0].kind");
    // Each refusal says what it is in words.
    assert_eq!(e.to_string(), "bodies[0].kind: a body kind expected");
}

/// A variant that holds nothing takes no data, in a text of either form: a number beside a unit's
/// name is refused and not left unread.
#[test]
fn data_on_a_variant_that_has_none_is_refused() {
    let mut m = every_kind();
    m.units = LengthUnit::Millimetre;
    let first = write(&m).unwrap();
    let mut with = m.clone();
    with.sources.push(scx_cadir_model::definition::Source {
        id: "s".into(),
        units: LengthUnit::Inch,
        surfaces: vec![],
        curves: vec![],
    });
    let second = write(&with).unwrap();
    for text in [&first, &second] {
        for (alone, at) in [("millimetre", "units.millimetre"), ("free", "free")] {
            let from = format!("\"{alone}\"");
            assert!(text.contains(&from), "{alone}");
            for data in ["42", "{}", "[]"] {
                let e = read(&text.replacen(&from, &format!("{{{from}:{data}}}"), 1)).unwrap_err();
                assert_eq!(e.cause, ReadCause::Expected("no data"), "{alone} {data}");
                assert!(e.at.ends_with(at), "{}", e.at);
            }
            let none = text.replacen(&from, &format!("{{{from}:null}}"), 1);
            assert_eq!(read(&none), read(text));
        }
    }
}
