// Written for solidcorex. Apache-2.0.
//! A surface with a definition, and a curve held by the net of a conic, in the model's JSON form
//! (PF10818): every kind and variant comes back the same value and text; what the form does not
//! know refuses the text by name; a model with neither is written as before; and what cannot be
//! used as stated is told without geometry, for its own surface or curve alone.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_4, FRAC_PI_8, PI, TAU};

use std::sync::Arc;

use scx_cadir_model::definition::*;
use scx_cadir_model::json::{self, FORMAT_2, MAX_SOURCES, ReadCause, WriteError, read, write};
use scx_cadir_model::{
    Coedge, Curve, CurveCarrier, Frame, Kind, LengthUnit, Model, NurbsCurve, NurbsPcurve,
    NurbsSurface, Pcurve, Placement, Sense, Surface, SurfaceCarrier,
};

fn id(s: &str) -> String {
    s.to_owned()
}

fn defined(definition: SurfaceDefinition) -> Defined {
    Defined {
        net: NurbsSurface {
            u_degree: 1,
            v_degree: 1,
            u_knots: vec![0.0, 0.0, 1.0, 1.0],
            v_knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![
                vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                vec![[1.0, 0.0, 0.0], [1.0, 1.0, 1.0 / 3.0]],
            ],
            weights: None,
            u_periodic: false,
            v_periodic: false,
        },
        weighted: false,
        definition,
        source: None,
        placement: None,
        map: None,
        claim: Claim {
            bound: Some(1e-7),
            basis: ClaimBasis::Proved,
            against: Against::Definition,
            aim: None,
        },
    }
}

fn model(surfaces: Vec<Defined>) -> Model {
    Model {
        units: LengthUnit::Millimetre,
        tolerance: Some(1e-5),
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
        surfaces: surfaces
            .into_iter()
            .enumerate()
            .map(|(i, d)| Surface {
                id: format!("s{i}"),
                carrier: SurfaceCarrier::Defined(Box::new(d)),
            })
            .collect(),
        sources: vec![],
    }
}

/// A whole circle of radius `r` about the z axis, by four quarters.
fn circle_net(r: f64) -> NurbsCurve {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let at = |x: f64, y: f64| [r * x, r * y, 0.0];
    NurbsCurve {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        points: vec![
            at(1.0, 0.0),
            at(1.0, 1.0),
            at(0.0, 1.0),
            at(-1.0, 1.0),
            at(-1.0, 0.0),
            at(-1.0, -1.0),
            at(0.0, -1.0),
            at(1.0, -1.0),
            at(1.0, 0.0),
        ],
        weights: Some(vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0]),
        periodic: false,
    }
}

fn form(curve: &str, exact: &str, net: NurbsCurve, within: Option<f64>) -> Curve {
    Curve {
        id: id(curve),
        carrier: CurveCarrier::Form(Box::new(CurveForm {
            exact: id(exact),
            net,
            weighted: false,
            within,
        })),
    }
}

/// A use of an edge whose pcurve holds a point multiplied by the weight `w`.
fn coedge(name: &str, w: f64) -> Coedge {
    Coedge {
        id: id(name),
        owner_loop: id("loop"),
        edge: id("edge"),
        sense: Sense::Forward,
        pcurve: Some(Pcurve::NurbsWeighted(NurbsPcurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![[0.0, 1.0], [29.0, w]],
            weights: Some(vec![1.0, w]),
        })),
    }
}

/// A thread's flank of six eighths of a turn.
fn wall() -> ScrewWall {
    ScrewWall {
        profile: id("flank"),
        range: [0.0, 1.0],
        origin: [0.0; 3],
        axis: [0.0, 0.0, 1.0],
        pitch: -1.5,
        radial: None,
        stations: (0..=6).map(|k| f64::from(k) * TAU / 8.0).collect(),
    }
}

fn about_z() -> Frame {
    Frame {
        origin: [0.0; 3],
        axis: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
    }
}

/// No turn, moved `x` along x.
fn along_x(x: f64) -> Placement {
    Placement {
        rows: [
            [1.0, 0.0, 0.0, x],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    }
}

fn plane(surface: &str) -> Surface {
    Surface {
        id: id(surface),
        carrier: SurfaceCarrier::Plane { frame: about_z() },
    }
}

fn line(curve: &str) -> Curve {
    Curve {
        id: id(curve),
        carrier: CurveCarrier::Line {
            origin: [0.0; 3],
            direction: [1.0, 0.0, 0.0],
        },
    }
}

/// A model of the one blend, with all it names.
fn whole(b: Blend) -> Model {
    let mut m = model(vec![defined(blend(b))]);
    m.surfaces.extend(["p1", "p2"].map(plane));
    m.curves.push(line("c1"));
    m
}

fn support(surface: &str) -> Support {
    Support {
        surface: id(surface),
        side: Some(Sense::Forward),
        foot: Some(Pcurve::Line {
            origin: [0.0, 2.0],
            direction: [1.0, 0.0],
        }),
        stated_kind: None,
        stands_for: None,
    }
}

/// A round of radius 2 on two planes.
fn round() -> Blend {
    Blend {
        supports: [support("p1"), support("p2")],
        spine: Some(id("c1")),
        size: Size::Constant(2.0),
        section: Section::Circle,
        asked: None,
        exact: None,
    }
}

fn blend(b: Blend) -> SurfaceDefinition {
    SurfaceDefinition::Blend(Box::new(b))
}

/// Every kind, with every variant of every enum in it, and each optional field both ways.
fn every_definition() -> Vec<SurfaceDefinition> {
    let law = |stations, weights: Option<Vec<f64>>| {
        Size::Law(RadiusLaw {
            stations,
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            values: vec![1.0, 2.0],
            weighted: weights.is_some(),
            weights,
        })
    };
    let sizes = vec![
        Size::Offsets([1.0, -0.5]),
        Size::Setbacks([1.0, 2.0]),
        law(Stations::CrossSection, None),
        law(Stations::RollingBall, Some(vec![1.0, 0.5])),
    ];
    let mut out: Vec<_> = sizes
        .into_iter()
        .map(|size| blend(Blend { size, ..round() }))
        .collect();
    let smooth = |order, fullness| Section::Smooth { order, fullness };
    for section in [
        Section::Chord,
        smooth(SmoothOrder::G2, Fullness::EqualArea),
        smooth(SmoothOrder::G3, Fullness::Unimodal),
        smooth(SmoothOrder::G4, Fullness::MiddleRadius(1.5)),
        smooth(SmoothOrder::G2, Fullness::Weight(-0.525)),
    ] {
        out.push(blend(Blend { section, ..round() }));
    }
    let mut full = round();
    full.section = Section::Chord;
    full.size = Size::Setbacks([1.0, 1.0]);
    full.asked = Some(Asked {
        size: AskedSize::Setbacks([1.0, 1.0]),
        wedge: 1.2,
    });
    full.supports[1].side = Some(Sense::Reversed);
    full.supports[1].stands_for = Some(StandsFor {
        surface: id("cyl"),
        over: Some([[0.0, 0.0], [1.0, 2.0]]),
        within: Some(1e-9),
        map: Some(UvMap {
            offset: [0.0, 0.0],
            scale: [2.0, 3.0],
            swapped: false,
        }),
    });
    full.supports[1].foot = Some(Pcurve::NurbsWeighted(NurbsPcurve {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        points: vec![[0.0, 0.0], [2.0, 2.0]],
        weights: Some(vec![1.0, 2.0]),
    }));
    let asked = |size| {
        blend(Blend {
            asked: Some(Asked { size, wedge: 1.2 }),
            ..full.clone()
        })
    };
    out.push(asked(AskedSize::Chord(1.5)));
    out.push(asked(AskedSize::DistanceAngle {
        distance: 1.0,
        angle: 0.7,
    }));
    out.push(blend(full));

    // a round of an exact class with no spine, side or foot: a ball between two nets
    let mut ball = round();
    ball.spine = None;
    for s in &mut ball.supports {
        (s.side, s.foot, s.stated_kind) = (None, None, Some(id("sphere")));
    }
    let along = SpineMap {
        offset: 1.0,
        scale: 2.0,
        along_v: true,
    };
    ball.exact = Some(ExactClass {
        class: id("point"),
        net_kind: Some(id("ball_patch")),
        along: Some(along),
        inputs: Some(ClassInputs {
            uv: [[0.0, 0.1], [0.2, 0.3]],
            offsets: [2.0, -2.0],
            centre: [1.0, 2.0, 3.0],
            within: 1e-9,
            ball_on_collapsed: true,
            radii_can_change: false,
        }),
    });
    out.push(blend(ball));

    for radial in [
        None,
        Some(RadialLaw {
            direction: [1.0, 0.0, 0.0],
            angles: vec![0.0, 3.0],
            offsets: vec![0.0, 0.2],
        }),
    ] {
        out.push(SurfaceDefinition::ScrewWall(Box::new(ScrewWall {
            radial,
            ..wall()
        })));
    }
    out.push(SurfaceDefinition::Offset(Offset {
        base: id("s0"),
        distance: -1.0,
    }));
    out.push(SurfaceDefinition::BallPatch(BallPatch {
        centre: [1.0, 2.0, 3.0],
        radius: 4.0,
    }));
    out.push(SurfaceDefinition::Form(Form {
        surface: id("torus"),
        start: Some([0.0, 0.5]),
    }));
    out
}

fn text(d: SurfaceDefinition) -> String {
    write(&model(vec![defined(d)])).unwrap()
}

/// `t` with `from` changed to `to`, which it must hold.
fn changed(t: &str, from: &str, to: &str) -> String {
    assert!(t.contains(from), "{from} is not in {t}");
    t.replacen(from, to, 1)
}

#[test]
fn every_definition_comes_back_the_same_and_writes_the_same_text() {
    let mut all: Vec<Defined> = every_definition().into_iter().map(defined).collect();
    all[0].placement = Some(Placement {
        rows: [
            [-25.4, 0.0, 0.0, 1.0],
            [0.0, 25.4, 0.0, -0.0],
            [0.0, 0.0, 25.4, 3.0],
        ],
    });
    all[0].map = Some(UvMap {
        offset: [1.0, 0.0],
        scale: [-1.0, 0.1],
        swapped: true,
    });
    all[1].claim = Claim {
        bound: None,
        basis: ClaimBasis::Estimated,
        against: Against::BaseNet,
        aim: Some(1e-6),
    };
    all[2].source = Some(id("other"));
    all[2].weighted = true;
    let nested = defined(blend(round()));
    let mut m = model(all);
    let mut held = form("e1", "circle", circle_net(1.0), None);
    if let CurveCarrier::Form(f) = &mut held.carrier {
        f.weighted = true;
    }
    m.curves = vec![form("e0", "circle", circle_net(1.0), Some(1e-12)), held];
    m.coedges = vec![coedge("use", 7.0), coedge("other_use", 0.5)];
    m.sources = vec![Source {
        id: id("other"),
        units: LengthUnit::Inch,
        surfaces: vec![Surface {
            id: id("p1"),
            carrier: SurfaceCarrier::Defined(Box::new(nested)),
        }],
        curves: vec![Curve {
            id: id("c1"),
            carrier: CurveCarrier::NurbsWeighted(NurbsCurve {
                degree: 1,
                knots: vec![0.0, 0.0, 1.0, 1.0],
                points: vec![[0.1, 0.0, 0.0], [0.7, 0.0, 0.0]],
                weights: Some(vec![1.0, 0.7]),
                periodic: false,
            }),
        }],
    }];
    let t = write(&m).unwrap();
    assert!(t.starts_with(&format!("{{\"format\":\"{FORMAT_2}\",")));
    let back = read(&t).unwrap();
    assert_eq!(back, m);
    assert_eq!(write(&back).unwrap(), t);
}

#[test]
fn a_definition_names_what_it_uses_each_time() {
    let mut b = round();
    b.supports[1].stands_for = Some(StandsFor {
        surface: id("p1"),
        over: None,
        within: None,
        map: None,
    });
    let uses = blend(b).uses();
    assert_eq!(uses.surfaces, ["p1", "p2", "p1"]);
    assert_eq!(uses.curves, ["c1"]);
}

#[test]
fn anything_not_known_in_a_definition_refuses_the_text_by_name() {
    let t = text(blend(round()));
    let key = |k: &str| ReadCause::UnknownKey(id(k));
    let variant = |k: &str| ReadCause::UnknownVariant(id(k));
    let cases = [
        // a kind
        (
            r#"{"blend":"#,
            r#"{"blend_of_three":"#,
            ".definition",
            variant("blend_of_three"),
        ),
        // a key, at each depth
        (r#""claim""#, r#""eased":true,"claim""#, "", key("eased")),
        (
            r#""section""#,
            r#""eased":true,"section""#,
            ".definition.blend",
            key("eased"),
        ),
        (
            r#""side""#,
            r#""weight":2,"side""#,
            ".definition.blend.supports[0]",
            key("weight"),
        ),
        (
            r#""origin":[0.0,2.0]"#,
            r#""origin":[0.0,2.0],"w":1"#,
            ".definition.blend.supports[0].foot.line",
            key("w"),
        ),
        // a variant
        (
            r#"{"constant":2.0}"#,
            r#"{"elliptic":2.0}"#,
            ".definition.blend.size",
            variant("elliptic"),
        ),
        (
            r#""section":"circle""#,
            r#""section":"cosine""#,
            ".definition.blend.section",
            variant("cosine"),
        ),
        // a field that is not there
        (
            r#""size":{"constant":2.0},"#,
            "",
            ".definition.blend",
            ReadCause::Missing("size"),
        ),
    ];
    for (from, to, at, cause) in cases {
        let e = read(&changed(&t, from, to)).unwrap_err();
        let at = format!("surfaces[0].carrier.defined{at}");
        assert_eq!((e.at, e.cause), (at, cause), "{to}");
    }
    for (from, to) in [
        (r#""section":"circle""#, r#""section":{"circle":3}"#),
        (r#"{"constant":2.0}"#, r#"{"constant":"2"}"#),
        (r#"{"constant":2.0}"#, r#"{"constant":1e999}"#),
    ] {
        read(&changed(&t, from, to)).unwrap_err();
    }
}

#[test]
fn a_key_not_known_in_an_old_record_refuses_the_second_form_alone() {
    let mut m = whole(round());
    let second = write(&m).unwrap();
    m.surfaces.remove(0);
    let first = write(&m).unwrap();
    let net = r#""u_degree":1,"#;
    for (from, to, at, key) in [
        (r#""units""#, r#""made_by":"x","units""#, "", "made_by"),
        (
            r#"{"plane":{"#,
            r#"{"plane":{"tilt":0,"#,
            "surfaces[1].carrier.plane",
            "tilt",
        ),
        (
            net,
            r#""u_degree":1,"closed":true,"#,
            "surfaces[0].carrier.defined.net",
            "closed",
        ),
    ] {
        let e = read(&changed(&second, from, to)).unwrap_err();
        assert_eq!(
            (e.at.as_str(), e.cause),
            (at, ReadCause::UnknownKey(id(key)))
        );
        if from != net {
            assert_eq!(read(&changed(&first, from, to)).unwrap(), m);
        }
    }
}

/// `sources` came with the second form: to a reader of the first it is a key like any other it
/// does not know, whatever it holds, as it was before.
#[test]
fn sources_in_the_first_form_are_ignored() {
    let m = model(vec![]);
    let first = write(&m).unwrap();
    let source = r#"[{"id":"a","units":"inch","surfaces":[],"curves":[]}]"#;
    for held in ["42", source] {
        let with = format!(r#""sources":{held},"units""#);
        let t = changed(&first, r#""units""#, &with);
        assert_eq!(read(&t).unwrap(), m, "{held}");
        let second = read(&changed(&t, json::FORMAT, FORMAT_2));
        if held == source {
            assert_eq!(second.unwrap().sources.len(), 1);
        } else {
            let e = second.unwrap_err();
            assert_eq!(
                (e.at.as_str(), e.cause),
                ("sources", ReadCause::Expected("an array"))
            );
        }
    }
}

#[test]
fn a_net_or_a_claim_not_read_is_refused() {
    let t = text(blend(round()));
    for (from, to) in [
        (r#""u_degree":1,"#, ""),
        (r#""basis":"proved""#, r#""basis":"sworn""#),
    ] {
        let e = read(&changed(&t, from, to)).unwrap_err();
        assert!(e.at.starts_with("surfaces[0].carrier.defined."), "{e}");
    }
}

#[test]
fn a_model_with_no_definition_is_written_as_before() {
    let mut m = model(vec![]);
    m.surfaces.push(Surface {
        id: id("s0"),
        carrier: SurfaceCarrier::Plane {
            frame: Frame {
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                x: [1.0, 0.0, 0.0],
            },
        },
    });
    // the text the crate gave before definitions (c882c2c036)
    let before = concat!(
        r#"{"format":"scx-cadir-model/1","units":"millimetre","tolerance":0.00001,"#,
        r#""description":[],"bodies":[],"regions":[],"shells":[],"faces":[],"loops":[],"#,
        r#""coedges":[],"edges":[],"vertices":[],"curves":[],"surfaces":[{"id":"s0","#,
        r#""carrier":{"plane":{"frame":{"origin":[0.0,0.0,0.0],"axis":[0.0,0.0,1.0],"#,
        r#""x":[1.0,0.0,0.0]}}}}]}"#
    );
    assert_eq!(write(&m).unwrap(), before);
    assert_eq!(read(before).unwrap(), m);
}

#[test]
fn the_first_form_holds_no_definition() {
    let t = text(blend(round()));
    let e = read(&changed(&t, FORMAT_2, json::FORMAT)).unwrap_err();
    assert_eq!(e.cause, ReadCause::Format(Some(id(json::FORMAT))));
}

#[test]
fn a_definition_that_is_not_json_or_gives_a_key_twice_refuses_the_text() {
    let t = text(blend(round()));
    for (from, to) in [
        (r#""section""#, r#""size":1,"section""#),
        (r#"{"constant":2.0}"#, r#"{"constant":2.}"#),
    ] {
        read(&changed(&t, from, to)).unwrap_err();
    }
}

#[test]
fn a_placement_is_a_similarity_or_refused() {
    // a quarter turn about z, of size `s`, with a translation
    let at = |s: f64, z: f64| Placement {
        rows: [[0.0, -s, 0.0, 7.0], [s, 0.0, 0.0, 8.0], [0.0, 0.0, z, 9.0]],
    };
    for s in [3.0, 25.4, 1e-200, 1e200] {
        for (z, mirrored) in [(s, false), (-s, true)] {
            let got = similarity(&at(s, z)).unwrap();
            assert!((got.scale / s - 1.0).abs() < 1e-14, "{s}");
            assert_eq!(got.mirrored, mirrored);
        }
    }
    let mut sheared = at(1.0, 1.0);
    sheared.rows[0][2] = 1e-9;
    let mut far = at(1.0, 1.0);
    far.rows[1][3] = f64::INFINITY;
    for bad in [at(1.0, 0.0), at(0.0, 0.0), at(1.0, 1.001), sheared, far] {
        assert_eq!(similarity(&bad), None, "{bad:?}");
    }
}

/// The faults of `m`, each with its surface's or curve's id.
fn found(m: &Model) -> Vec<(String, Fault)> {
    faults(m)
        .into_iter()
        .map(|f| match f.kind {
            Kind::Curve => (m.curves[f.index].id.clone(), f.fault),
            _ => (m.surfaces[f.index].id.clone(), f.fault),
        })
        .collect()
}

fn offset(base: &str) -> SurfaceDefinition {
    SurfaceDefinition::Offset(Offset {
        base: id(base),
        distance: 1.0,
    })
}

fn missing(surface: &str) -> Fault {
    Fault::Missing {
        kind: Kind::Surface,
        id: surface.into(),
    }
}

#[test]
fn an_id_costs_the_definitions_made_from_it_and_no_other() {
    let mut m = model(vec![
        defined(blend(round())),
        defined(offset("s0")),
        defined(offset("p2")),
        defined(offset("twice")),
    ]);
    m.curves.push(line("c1"));
    m.surfaces.extend(["p1", "p2", "twice", "twice"].map(plane));
    let twice = Fault::Ambiguous {
        kind: Kind::Surface,
        id: "twice".into(),
    };
    assert_eq!(found(&m), [(id("s3"), twice.clone())]);
    // the offset of the round is lost with the round, not left as an offset of its net
    m.surfaces[4].id = id("elsewhere");
    assert_eq!(
        found(&m),
        [
            (id("s0"), missing("p1")),
            (id("s1"), missing("p1")),
            (id("s3"), twice),
        ]
    );
}

/// A thousand surfaces made from one that names a long id, and a chain on it, share that id:
/// their faults hold it once, not once each.
#[test]
fn a_long_id_that_names_nothing_is_held_once_for_all_made_from_it() {
    let long = "x".repeat(8192);
    let mut all = vec![defined(offset(&long))];
    all.extend((0..1024).map(|_| defined(offset("s0"))));
    // s1025 on s1024, and so on
    all.extend((1025..1035).map(|i| defined(offset(&format!("s{}", i - 1)))));
    let faults = faults(&model(all));
    assert_eq!(faults.len(), 1035);
    let ids: Vec<&Arc<str>> = faults
        .iter()
        .map(|f| match &f.fault {
            Fault::Missing { id, .. } => id,
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(**ids[0], *long);
    assert!(ids.iter().all(|id| Arc::ptr_eq(id, ids[0])));
}

#[test]
fn a_definition_looks_in_its_source_and_one_inside_a_source_in_that() {
    let source = |name: &str, surfaces| Source {
        id: id(name),
        units: LengthUnit::Inch,
        surfaces,
        curves: vec![],
    };
    let from = |name: &str, base: &str| Defined {
        source: Some(id(name)),
        ..defined(offset(base))
    };
    let inner = || Surface {
        id: id("inner"),
        carrier: SurfaceCarrier::Defined(Box::new(defined(offset("p")))),
    };
    // `p` is the model's own too, which no source sees
    let mut m = model(vec![
        from("a", "p"),
        from("b", "p"),
        from("c", "p"),
        from("d", "p"),
        from("a", "inner"),
        from("b", "inner"),
    ]);
    m.surfaces.push(plane("p"));
    m.sources = vec![
        source("a", vec![plane("p"), inner()]),
        source("b", vec![inner()]),
        source("d", vec![plane("p")]),
        source("d", vec![plane("p")]),
    ];
    assert_eq!(
        found(&m),
        [
            (id("s1"), missing("p")),
            (id("s2"), Fault::NoSource(Arc::from("c"))),
            (id("s3"), Fault::AmbiguousSource(Arc::from("d"))),
            (id("s5"), missing("p")),
        ]
    );
}

#[test]
fn circles_and_towers_cost_their_definitions_and_end() {
    // two offsets of each other, the one through a placement
    let mut m = model(vec![defined(offset("placed")), defined(offset("s0"))]);
    m.surfaces.push(Surface {
        id: id("placed"),
        carrier: SurfaceCarrier::Placed {
            basis: id("s1"),
            placement: along_x(1.0),
        },
    });
    let all = found(&m);
    assert_eq!(all.len(), 2);
    for (_, fault) in all {
        assert!(matches!(fault, Fault::Cycle { .. }), "{fault:?}");
    }

    // a tower of offsets on a plane, tall enough to end a walk by recursion
    let tall = 100_000;
    let on = |i: usize| match i {
        0 => id("p"),
        i => format!("s{}", i - 1),
    };
    let mut m = model((0..tall).map(|i| defined(offset(&on(i)))).collect());
    m.surfaces.push(plane("p"));
    let all = found(&m);
    assert_eq!(all.len(), tall - MAX_NESTED);
    assert_eq!(all[0], (format!("s{MAX_NESTED}"), Fault::TooDeep));
    // from the top down it is the same
    m.surfaces.reverse();
    assert_eq!(found(&m).len(), tall - MAX_NESTED);
}

#[test]
fn a_shared_tail_is_as_deep_as_the_way_to_it() {
    // ten offsets on a plane; one on them, and seven, of which the last is the 17th
    let named = |name: String, base: String| Surface {
        id: name,
        carrier: SurfaceCarrier::Defined(Box::new(defined(offset(&base)))),
    };
    let tower = |name: &str, on: &str, n: usize| -> Vec<Surface> {
        (1..=n)
            .map(|i| match i {
                1 => named(format!("{name}1"), id(on)),
                i => named(format!("{name}{i}"), format!("{name}{}", i - 1)),
            })
            .collect()
    };
    let mut m = model(vec![]);
    let long = tower("long", "tail10", 7);
    let short = tower("short", "tail10", 1);
    let tail = tower("tail", "p", 10);
    let p = vec![plane("p")];
    for parts in [
        [&short, &long, &tail, &p],
        [&p, &tail, &long, &short],
        [&long, &short, &p, &tail],
    ] {
        for from_the_top in [false, true] {
            m.surfaces = parts
                .iter()
                .flat_map(|part| {
                    let mut part = (*part).clone();
                    if from_the_top {
                        part.reverse();
                    }
                    part
                })
                .collect();
            assert_eq!(found(&m), [(id("long7"), Fault::TooDeep)]);
        }
    }
}

#[test]
fn a_placement_or_a_map_that_keeps_no_shape_costs_its_definition() {
    let mut sheared = along_x(0.0);
    sheared.rows[0][1] = 0.1;
    let of = |placement, scale| Defined {
        placement: Some(placement),
        map: Some(UvMap {
            offset: [0.0, 0.0],
            scale,
            swapped: true,
        }),
        ..defined(offset("p"))
    };
    let mut m = model(vec![
        of(along_x(3.0), [-1.0, 2.0]),
        of(sheared, [1.0, 1.0]),
        of(along_x(0.0), [1.0, 0.0]),
        of(along_x(0.0), [f64::NAN, 1.0]),
    ]);
    m.surfaces.push(plane("p"));
    assert_eq!(
        found(&m),
        [
            (id("s1"), Fault::Placement),
            (id("s2"), Fault::Map),
            (id("s3"), Fault::Map),
        ]
    );
}

/// A straight or round section of `size`, its supports' sides not stated, of the class
/// `name` read with `inputs`.
fn exact(section: Section, name: &str, size: Size, inputs: [f64; 2]) -> Blend {
    let mut b = round();
    b.section = section;
    b.size = size;
    for s in &mut b.supports {
        s.side = None;
    }
    b.exact = Some(ExactClass {
        class: id(name),
        net_kind: None,
        along: None,
        inputs: Some(ClassInputs {
            uv: [[0.0; 2]; 2],
            offsets: inputs,
            centre: [0.0; 3],
            within: 1e-6,
            ball_on_collapsed: false,
            radii_can_change: false,
        }),
    });
    b
}

fn chord(size: [f64; 2], inputs: [f64; 2]) -> Blend {
    exact(Section::Chord, "chord", Size::Offsets(size), inputs)
}

fn ball(radius: f64, inputs: [f64; 2]) -> Blend {
    exact(Section::Circle, "line", Size::Constant(radius), inputs)
}

#[test]
fn an_exact_chord_keeps_the_signs_of_its_offsets_and_is_contradicted_by_others() {
    for inputs in [[2.0, 3.0], [-2.0, 3.0], [2.0, -3.0], [-2.0, -3.0]] {
        let mut m = whole(chord(inputs, inputs));
        assert_eq!(found(&m), []);
        assert_eq!(read(&write(&m).unwrap()).unwrap(), m);
        // the two offsets stand without the class's inputs too
        let SurfaceCarrier::Defined(d) = &mut m.surfaces[0].carrier else {
            panic!("not defined");
        };
        let SurfaceDefinition::Blend(b) = &mut d.definition else {
            panic!("not a blend");
        };
        b.exact.as_mut().unwrap().inputs = None;
        assert_eq!(found(&m), []);
    }
    // the rounding of a change of unit and back is no disagreement
    let there = |x: f64| x / 25.4 * 25.4;
    let near = chord([there(2.1), there(-3.3)], [2.1, -3.3]);
    assert_eq!(near.contradiction(), None);
    // neither of two that differ wins, by length or by sign
    for size in [[2.0, 3.0 + 1e-9], [2.0, -3.0], [2.0, 3.5]] {
        let inputs = [2.0, 3.0];
        let why = Contradiction::Inputs { size, inputs };
        assert_eq!(
            found(&whole(chord(size, inputs))),
            [(id("s0"), Fault::Contradicted(why))]
        );
    }
}

#[test]
fn a_side_signs_offsets_and_a_radius_once() {
    let sides = |mut b: Blend, first| {
        b.supports[0].side = Some(first);
        b.supports[1].side = Some(Sense::Forward);
        b.contradiction().is_some()
    };
    // stated towards the ball, which lies against the first support's normal
    assert!(!sides(chord([2.0, 3.0], [-2.0, 3.0]), Sense::Reversed));
    assert!(sides(chord([2.0, 3.0], [-2.0, 3.0]), Sense::Forward));
    assert!(!sides(ball(2.0, [-2.0, 2.0]), Sense::Reversed));
    assert!(sides(ball(2.0, [-2.0, 2.0]), Sense::Forward));
    // with no side stated a radius says how far and not which way
    assert_eq!(ball(2.0, [-2.0, 2.0]).contradiction(), None);
    assert!(ball(2.0, [-2.0, 2.5]).contradiction().is_some());
}

#[test]
fn setbacks_held_are_those_asked_for() {
    let held = |asked| Blend {
        section: Section::Chord,
        size: Size::Setbacks([1.0, 2.0]),
        asked: Some(Asked {
            size: AskedSize::Setbacks(asked),
            wedge: 1.0,
        }),
        ..round()
    };
    assert_eq!(held([1.0, 2.0]).contradiction(), None);
    assert_eq!(
        held([1.0, 2.5]).contradiction(),
        Some(Contradiction::Asked {
            size: [1.0, 2.0],
            asked: [1.0, 2.5],
        })
    );
}

#[test]
fn sizes_sections_and_classes_go_together_or_make_no_blend() {
    let with = |section, size| {
        let b = Blend {
            section,
            size,
            ..round()
        };
        found(&whole(b)) == [(id("s0"), Fault::NoKind)]
    };
    let smooth = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let law = Size::Law(RadiusLaw {
        stations: Stations::CrossSection,
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        values: vec![1.0, 2.0],
        weights: None,
        weighted: false,
    });
    let (offsets, setbacks) = (Size::Offsets([1.0, -2.0]), Size::Setbacks([1.0, 2.0]));
    let radius = Size::Constant(2.0);
    for (section, right, wrong) in [
        (
            Section::Chord,
            vec![&offsets, &setbacks, &law],
            vec![&radius],
        ),
        (
            Section::Circle,
            vec![&radius, &law],
            vec![&offsets, &setbacks],
        ),
        (smooth, vec![&radius], vec![&offsets, &setbacks, &law]),
    ] {
        for size in right {
            assert!(!with(section, size.clone()), "{section:?} {size:?}");
        }
        for size in wrong {
            assert!(with(section, size.clone()), "{section:?} {size:?}");
        }
    }
    assert!(with(Section::Circle, Size::Constant(0.0)));
    assert!(with(Section::Chord, Size::Setbacks([1.0, 0.0])));
    // a class of another section
    assert!(!exact(Section::Circle, "chord", radius.clone(), [2.0, 2.0]).is_a_kind());
    assert!(!exact(Section::Chord, "line", offsets.clone(), [1.0, -2.0]).is_a_kind());
    assert!(!exact(Section::Chord, "chord", setbacks, [1.0, 2.0]).is_a_kind());
    assert!(!exact(smooth, "line", radius, [2.0, 2.0]).is_a_kind());

    // a size asked for at a wedge that is none, or that leaves its angle no room
    let asked = |section, size, wedge| {
        let b = Blend {
            section,
            size: offsets.clone(),
            asked: Some(Asked { size, wedge }),
            ..round()
        };
        b.is_a_kind()
    };
    let angle = |angle| AskedSize::DistanceAngle {
        distance: 1.0,
        angle,
    };
    assert!(asked(Section::Chord, angle(1.0), 2.0));
    assert!(!asked(Section::Circle, angle(1.0), 2.0));
    assert!(!asked(Section::Chord, angle(1.2), 2.0));
    assert!(!asked(Section::Chord, AskedSize::Chord(0.0), 2.0));
    for wedge in [0.0, -1.0, PI, f64::NAN] {
        assert!(!asked(Section::Chord, AskedSize::Chord(1.0), wedge));
    }
}

#[test]
fn a_weight_is_a_number_below_one() {
    let with = |w| {
        found(&whole(Blend {
            section: Section::Smooth {
                order: SmoothOrder::G2,
                fullness: Fullness::Weight(w),
            },
            ..round()
        }))
    };
    for w in [-40.0, -0.5252, 0.0, 0.999] {
        assert_eq!(with(w), [], "{w}");
    }
    // 2 is one kernel's mark for the equal-area rule, never a weight
    for w in [1.0, 2.0, f64::NEG_INFINITY, f64::NAN] {
        let all = with(w);
        assert!(matches!(all[..], [(_, Fault::Weight(_))]), "{w}: {all:?}");
    }
}

#[test]
fn a_form_is_of_a_line_a_circle_or_an_ellipse_placed_or_not() {
    let mut m = model(vec![]);
    let curve = |name: &str, carrier| Curve {
        id: id(name),
        carrier,
    };
    let net = || circle_net(1.0);
    m.curves = vec![
        curve(
            "circle",
            CurveCarrier::Circle {
                frame: about_z(),
                radius: 1.0,
            },
        ),
        curve(
            "moved",
            CurveCarrier::Placed {
                basis: id("circle"),
                placement: along_x(5.0),
            },
        ),
        curve(
            "moved_again",
            CurveCarrier::Placed {
                basis: id("moved"),
                placement: along_x(5.0),
            },
        ),
        curve(
            "moved_parabola",
            CurveCarrier::Placed {
                basis: id("parabola"),
                placement: along_x(5.0),
            },
        ),
        line("line"),
        curve(
            "parabola",
            CurveCarrier::Parabola {
                frame: about_z(),
                focal: 1.0,
            },
        ),
        form("good", "circle", net(), None),
        form("placed", "moved", net(), None),
        form("placed_twice", "moved_again", net(), None),
        form("placed_no_conic", "moved_parabola", net(), None),
        form("straight", "line", net(), None),
        form("of_a_parabola", "parabola", net(), None),
        form("of_a_form", "good", net(), None),
        form("nothing", "gone", net(), None),
    ];
    let gone = Fault::Missing {
        kind: Kind::Curve,
        id: "gone".into(),
    };
    assert_eq!(
        found(&m),
        [
            (
                id("placed_no_conic"),
                Fault::NotExact(Arc::from("moved_parabola")),
            ),
            (id("of_a_parabola"), Fault::NotExact(Arc::from("parabola"))),
            (id("of_a_form"), Fault::NotExact(Arc::from("good"))),
            (id("nothing"), gone),
        ]
    );
    let t = write(&m).unwrap();
    assert!(t.starts_with(&format!("{{\"format\":\"{FORMAT_2}\",")));
}

/// The offsets `(b - a cos w) / sin w` and `(a - b cos w) / sin w` of setbacks 1 and 2 at a wedge
/// of 60 degrees are the root of 3 and 0: one side of such a chamfer is its support itself.
#[test]
fn an_offset_of_a_chamfer_may_be_nothing() {
    let root = 3.0_f64.sqrt();
    let (cos, sin) = (0.5, 0.5 * root);
    let offset = |own: f64, other: f64| (other - own * cos) / sin;
    let sizes = [offset(1.0, 2.0), offset(2.0, 1.0)];
    assert!((sizes[0] - root).abs() < 1e-15);
    assert_eq!(sizes[1], 0.0);
    for order in [[0, 1], [1, 0]] {
        let pick = |of: [f64; 2]| order.map(|i| of[i]);
        let (size, asked) = (pick(sizes), pick([1.0, 2.0]));
        let mut b = chord(size, size);
        b.asked = Some(Asked {
            size: AskedSize::Setbacks(asked),
            wedge: PI / 3.0,
        });
        let m = whole(b);
        assert_eq!(found(&m), []);
        assert_eq!(read(&write(&m).unwrap()).unwrap(), m);
        // what rounding leaves of the nothing is judged by the lengths it came from
        for left in [-3e-16, 3e-16] {
            let near = size.map(|x| if x == 0.0 { left } else { x });
            assert_eq!(chord(near, size).contradiction(), None);
        }
        let off = size.map(|x| if x == 0.0 { 1e-9 } else { x });
        assert!(chord(off, size).contradiction().is_some());
    }
}

/// The stations of `n` spans from `from` to `to` and their half angles, as a kernel makes them:
/// each rounded on its own, the last set to `to`.
fn run(from: f64, to: f64, n: u32) -> (Vec<f64>, Vec<f64>) {
    let stations = (0..=n)
        .map(|k| match k {
            k if k == n => to,
            k => from + (to - from) * f64::from(k) / f64::from(n),
        })
        .collect();
    (stations, vec![0.5 * (to - from) / f64::from(n); n as usize])
}

/// How far each half angle is from half its span's width, in ε of itself.
fn off((stations, halves): &(Vec<f64>, Vec<f64>)) -> Vec<f64> {
    stations
        .windows(2)
        .zip(halves)
        .map(|(w, h)| (h - 0.5 * (w[1] - w[0])).abs() / (h * f64::EPSILON))
        .collect()
}

#[test]
fn half_angles_follow_the_widths_but_for_the_stations_rounding() {
    // threads of 5 to 20 turns, 16 or 32 spans a turn: past 64 ε for all but the first
    for (turns, spans, worst) in [
        (5, 16, 56.0),
        (10, 16, 148.0),
        (10, 32, 311.0),
        (20, 32, 474.0),
    ] {
        let wall = run(0.0, f64::from(turns) * TAU, turns * spans);
        let most = off(&wall).into_iter().fold(0.0, f64::max);
        assert_eq!(most.round(), worst);
        assert!(half_angles_follow(&wall.0, &wall.1));
    }
    // one turn of 256 spans: 24 of them are past 64 ε, the worst the 166th
    let turn = run(0.0, TAU, 256);
    let far = off(&turn);
    assert_eq!(far.iter().filter(|x| **x > 64.0).count(), 24);
    assert_eq!((far[165] * 100.0).round(), 14770.0);
    assert!(far.iter().all(|x| *x <= far[165]));
    assert!(half_angles_follow(&turn.0, &turn.1));
    // and back: half the widths of what was sent are half angles of the same wall
    let back: Vec<f64> = turn.0.windows(2).map(|w| 0.5 * (w[1] - w[0])).collect();
    assert!(half_angles_follow(&turn.0, &back));

    // a run that ends at no turn: its last stations are small, and off by the run's rounding
    let (mut stations, mut halves) = run(-40.0 * TAU, 0.0, 40 * 64);
    assert!(half_angles_follow(&stations, &halves));
    // a last station set to its end, where the rule of the others gives the next number
    let (from, to, n) = (-0.9, -0.5, 3.0);
    assert_ne!(from + (to - from) * n / n, to);
    let (set, half) = run(from, to, 3);
    assert_eq!(set[3], to);
    assert!(half_angles_follow(&set, &half));
    // carried on with spans of another width: each against its own
    let (more, wider) = run(0.0, TAU, 16);
    stations.extend(&more[1..]);
    halves.extend(&wider);
    assert!(half_angles_follow(&stations, &halves));
    // one half angle of its own, by far less than shows
    halves[7] += 1e-11;
    assert!(!half_angles_follow(&stations, &halves));
    halves.pop();
    assert!(!half_angles_follow(&stations, &halves));
}

#[test]
fn spans_of_the_widest_half_angle_may_be_wider_by_the_stations_rounding() {
    // four half turns one after another, of four spans each, every half angle an eighth of pi
    let (mut stations, mut halves) = (vec![0.0], vec![]);
    for k in 0..4 {
        let (more, half) = run(f64::from(k) * PI, f64::from(k + 1) * PI, 4);
        stations.extend(&more[1..]);
        halves.extend(half);
    }
    assert!(halves.iter().all(|h| *h == FRAC_PI_8));
    let wide: Vec<usize> = (0..16)
        .filter(|&i| stations[i + 1] - stations[i] > FRAC_PI_4)
        .collect();
    assert_eq!(wide, [11, 12, 15]);
    assert!(half_angles_follow(&stations, &halves));
    let wall_of = |stations: Vec<f64>| ScrewWall { stations, ..wall() };
    assert!(wall_of(stations.clone()).is_a_wall());

    // a half angle past it, by far less than shows
    let (over, half) = run(0.0, PI * (1.0 + 1e-12), 4);
    assert!(!half_angles_follow(&over, &half));
    assert!(!wall_of(over).is_a_wall());
    assert!(!half_angles_follow(&[1e15, 1e15 + 0.5], &[0.25]));
    // so far out that the rounding is as wide as the span, or lets a whole turn pass
    assert!(!wall_of(vec![1e16, 1e16 + 2.0]).is_a_wall());
    assert!(!wall_of(vec![4e15, 4e15 + 7.5]).is_a_wall());
}

#[test]
fn a_wall_has_rising_stations_an_axis_and_a_whole_taper() {
    assert!(wall().is_a_wall());
    // eighths of a turn, far from no turn: the rounding of the stations makes none too wide
    let (stations, _) = run(-300.0 * TAU, 0.0, 2400);
    assert!(ScrewWall { stations, ..wall() }.is_a_wall());
    let taper = |angles: &[f64], offsets: &[f64]| {
        Some(RadialLaw {
            direction: [1.0, 0.0, 0.0],
            angles: angles.to_vec(),
            offsets: offsets.to_vec(),
        })
    };
    for bad in [
        ScrewWall {
            stations: vec![0.0],
            ..wall()
        },
        ScrewWall {
            stations: vec![0.0, 0.5, 0.5],
            ..wall()
        },
        ScrewWall {
            stations: vec![0.0, 0.8],
            ..wall()
        },
        ScrewWall {
            axis: [0.0; 3],
            ..wall()
        },
        ScrewWall {
            pitch: 0.0,
            ..wall()
        },
        ScrewWall {
            range: [1.0, 0.0],
            ..wall()
        },
        ScrewWall {
            radial: taper(&[0.0, 1.0], &[0.0]),
            ..wall()
        },
        ScrewWall {
            radial: taper(&[1.0, 0.0], &[0.0, 1.0]),
            ..wall()
        },
        ScrewWall {
            radial: taper(&[], &[]),
            ..wall()
        },
    ] {
        assert!(!bad.is_a_wall(), "{bad:?}");
        let mut m = model(vec![defined(SurfaceDefinition::ScrewWall(Box::new(bad)))]);
        m.curves.push(line("flank"));
        assert_eq!(found(&m), [(id("s0"), Fault::NoWall)]);
    }
}

#[test]
fn a_text_holds_so_many_sources_and_no_more() {
    let of = |n: usize| {
        let mut m = model(vec![]);
        m.sources = (0..n)
            .map(|i| Source {
                id: format!("{i}"),
                units: LengthUnit::Inch,
                surfaces: vec![],
                curves: vec![],
            })
            .collect();
        write(&m)
    };
    let most = of(MAX_SOURCES).unwrap();
    read(&most).unwrap();
    assert_eq!(
        of(MAX_SOURCES + 1).unwrap_err(),
        WriteError::Sources(MAX_SOURCES + 1)
    );
    let one_more = r#""sources":[{"id":"x","units":"inch","surfaces":[],"curves":[]},"#;
    let e = read(&changed(&most, r#""sources":["#, one_more)).unwrap_err();
    assert_eq!(e.cause, ReadCause::Sources(MAX_SOURCES + 1));
}
