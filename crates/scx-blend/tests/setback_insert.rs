// Written for solidcorex. Apache-2.0.
//! The Setback's fill in the body (row `BL14d`'s truth). On the block `[0, 10]³` at the
//! corner `(10, 10, 10)`, with rounds `rᵢ` set back `sᵢ` along their edges (the rule's grown
//! to the least scale whose graph fill is certified, [`g1_scale`]), the blended body is a
//! solid that passes the check, the fill is the graph fill's six faces with its own springs,
//! and a second run is bit equal. Its volume is bounded in closed form: each round takes its corner section
//! `rᵢ² (1 − π/4)` off its straight run `10 − sᵢ`, those runs are disjoint and outside the
//! setback box `Π [10 − sᵢ, 10]`, and inside the box the fill takes some of the block's
//! corner and leaves some, so
//!
//! `1000 − Σ rᵢ² (1 − π/4)(10 − sᵢ) − Π sᵢ < V < 1000 − Σ rᵢ² (1 − π/4)(10 − sᵢ)`.
//!
//! The fill itself has no closed form, so nothing tighter is claimed (research 80 R16).
//! What the fill does not take stays refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerEvent, FillError, HoleError, InsertError,
    ScaleFound, ScaleGrid, SetBack, SetbackError, SetbackWhy, Size, TooShortWhy, blend_with,
    g1_scale, plan, setback_fill, setback_hole,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Rho, Section};
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// The scale the corner's setbacks grow to for its fill: 1 where it builds at them, else the
/// least whose graph fill is certified ([`g1_scale`]).
fn grown(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> f64 {
    let doc = Document::default();
    let planned = plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let corner = planned
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let at_one = setback_fill(
        body,
        &planned,
        asks,
        corner,
        opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    if at_one.is_ok() {
        return 1.0;
    }
    let search = g1_scale(
        body,
        &planned,
        asks,
        corner,
        opts,
        ScaleGrid::THOUSANDTHS,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let ScaleFound::At { scale, .. } = search.found else {
        panic!("{search:?}")
    };
    scale
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// Blends the corner with radii `r` along x, y and z under `opts`, and checks it against
/// the bounds above for setbacks `s` grown to the fill's scale ([`grown`]); twice, bit equal.
fn filled(r: [f64; 3], s: [f64; 3], opts: &BlendOptions) {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = if r[0] == r[1] && r[1] == r[2] {
        vec![ask(vec![x, y, z], r[0])]
    } else {
        vec![ask(vec![x], r[0]), ask(vec![y], r[1]), ask(vec![z], r[2])]
    };
    let k = grown(&body, &asks, opts);
    eprintln!("{r:?}: grown {k}");
    let s = s.map(|s| s * k);
    let a = run(&body, &asks, opts).unwrap();
    let out = &a.done.body;
    sound(out);
    // the block's six faces, the three rounds and the fill's six faces
    assert_eq!(out.faces().len(), 15, "{r:?}");
    assert_eq!(a.made.len(), 3);
    let fills = a.fills();
    let [fill] = fills.as_slice() else {
        panic!("{:?}", a.fills());
    };
    assert_eq!(fill.faces().len(), 6);
    for f in fill.faces() {
        assert!(out.face(*f).is_some());
    }
    // the graph fill's springs are its own
    assert!(fill.sides().is_empty());
    let straight: f64 = r
        .iter()
        .zip(s)
        .map(|(r, s)| r * r * (1.0 - FRAC_PI_4) * (10.0 - s))
        .sum();
    let upper = 1000.0 - straight;
    let lower = upper - s[0] * s[1] * s[2];
    let v = vol(out);
    assert!(lower < v && v < upper, "{r:?}: {lower} < {v} < {upper}");
    let b = run(&body, &asks, opts).unwrap();
    assert_eq!(
        scx_record::encode(out).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
    assert_eq!(a.fills(), b.fills());
}

#[test]
fn unequal_rounds_at_a_block_corner_are_filled() {
    // the least along an edge is the larger of its neighbours' radii, the default
    // max(1.5 r, least + r/4) (corner.rs reads them off by hand)
    filled([1.0, 2.0, 3.0], [3.25, 3.5, 4.5], &BlendOptions::default());
    filled(
        [1.0, 1.5, 2.0],
        [2.25, 2.375, 3.0],
        &BlendOptions::default(),
    );
}

#[test]
fn an_asked_setback_on_equal_rounds_is_filled() {
    let body = block();
    let [x, _, _] = corner_edges(&body);
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(2.0),
        }],
        ..BlendOptions::default()
    };
    filled([1.0; 3], [2.0, 1.5, 1.5], &opts);
}

#[test]
fn what_the_fill_does_not_take_stays_refused_by_name() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    // a conic round's section is no circle: the vertex blend's later row
    let conic = BlendAsk {
        edges: vec![x, y, z],
        size: Size::Radius(mm(1.0)),
        section: Section::Conic(Rho::new(0.5).unwrap()),
    };
    let err = run(&body, &[conic], &BlendOptions::default()).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::ViaSetback {
                event: CornerEvent::Ball,
                why: SetbackWhy::Section,
                ..
            }
        ),
        "{err:?}"
    );
    assert_eq!(err.row(), Some("BL14g"));
    assert_eq!(err.kind(), ErrorKind::Unsupported);
    // (two unequal rounds turning at a sharp edge are filled since row BL14f:
    // turn_setback.rs)
    // a setback asked under the least is the caller's to fix
    let short = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(2.5),
        }],
        ..BlendOptions::default()
    };
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let err = run(&body, &asks, &short).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::Fill {
                cause: FillError::Hole(_),
                ..
            }
        ),
        "{err:?}"
    );
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert_eq!(err.row(), None);
}

/// Blends the block corner with `asks` (each of one edge, x, y and z in that order) under
/// the default options, and checks it against the bounds above with each edge's section
/// area `area` in place of `r² (1 − π/4)` and the hole's setbacks ([`setback_hole`]) grown
/// ([`grown`]); the n-sided patch's every side's gap proved; twice, bit equal.
fn corner_filled(asks: &[BlendAsk], area: [f64; 3], opts: &BlendOptions) {
    let body = block();
    let edges = corner_edges(&body);
    let doc = Document::default();
    let planned = plan(
        &body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let corner = planned
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let hole = setback_hole(
        &body,
        &planned,
        asks,
        corner,
        opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let k = grown(&body, asks, opts);
    let s = edges.map(|e| {
        hole.setbacks
            .iter()
            .find(|s| s.edge == e)
            .unwrap()
            .chosen
            .mm()
            * k
    });
    let a = run(&body, asks, opts).unwrap();
    let out = &a.done.body;
    sound(out);
    assert_eq!(out.faces().len(), 15, "{area:?}");
    assert_eq!(a.made.len(), 3);
    let fills = a.fills();
    let [fill] = fills.as_slice() else {
        panic!("{:?}", a.fills());
    };
    assert_eq!(fill.faces().len(), 6);
    // the graph fill's springs are its own; beside a chamfer the n-sided patch's sides proved
    if !fill.sides().is_empty() {
        assert_eq!(fill.sides().len(), 6);
        for b in fill.sides() {
            match b {
                SpanBound::Bounded(l) => assert!(l.mm() < 1e-9, "{area:?}: {b:?}"),
                SpanBound::Unbounded => panic!("{area:?}: unbounded"),
            }
        }
    }
    let straight: f64 = area.iter().zip(s).map(|(a, s)| a * (10.0 - s)).sum();
    let upper = 1000.0 - straight;
    let lower = upper - s[0] * s[1] * s[2];
    let v = vol(out);
    assert!(lower < v && v < upper, "{area:?}: {lower} < {v} < {upper}");
    let b = run(&body, asks, opts).unwrap();
    assert_eq!(
        scx_record::encode(out).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
    assert_eq!(a.fills(), b.fills());
}

/// Row `BL14g`'s chord: a chamfer of distances `d₁` (on the top face) and `d₂` along x
/// meeting rounds of radius 1 along y and z takes the triangle `d₁ d₂ / 2` off its run.
/// Unasked, the chamfer goes first and the rounds end on it (row `PF8825`,
/// `round_on_bevel.rs`); the setback fill is the one asked, so each edge asks the setback the fill would choose.
#[test]
fn a_chamfer_meeting_rounds_at_a_block_corner_is_filled() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let faces = |e: EdgeId| -> Vec<_> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let top = faces(x).into_iter().find(|f| faces(y).contains(f)).unwrap();
    let round = 1.0 - FRAC_PI_4;
    for d in [[1.0, 1.0], [1.0, 2.0]] {
        let asks = [
            BlendAsk {
                edges: vec![x],
                size: Size::Chamfer(Chamfer::Distances {
                    first: mm(d[0]),
                    second: mm(d[1]),
                    along: top,
                }),
                section: Section::Chord,
            },
            ask(vec![y], 1.0),
            ask(vec![z], 1.0),
        ];
        let body = block();
        let planned = plan(
            &body,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let corner = planned
            .corners()
            .iter()
            .find(|c| c.blended().len() == 3)
            .unwrap();
        let hole = setback_hole(
            &body,
            &planned,
            &asks,
            corner,
            &BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let opts = BlendOptions {
            setbacks: hole
                .setbacks
                .iter()
                .map(|s| SetBack {
                    edge: s.edge,
                    vertex: None,
                    distance: s.chosen,
                })
                .collect(),
            ..BlendOptions::default()
        };
        corner_filled(&asks, [0.5 * d[0] * d[1], round, round], &opts);
    }
}

/// Row `BL14g`'s chord width: on the block's square wedges a chord width `w` is the round of
/// radius `w / √2`, so each takes `(w² / 2)(1 − π/4)` off its run.
#[test]
fn chord_width_rounds_at_a_block_corner_are_filled() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let width = |e: EdgeId, w: f64| BlendAsk {
        edges: vec![e],
        size: Size::ChordWidth(mm(w)),
        section: Section::Circle,
    };
    let area = |w: f64| 0.5 * w * w * (1.0 - FRAC_PI_4);
    let asks = [width(x, 2.0), width(y, 3.0), width(z, 4.0)];
    corner_filled(
        &asks,
        [area(2.0), area(3.0), area(4.0)],
        &BlendOptions::default(),
    );
}

/// Setbacks asked at the rule's own for rounds 1, 2 and 3 (3.25, 3.5 and 4.5, which the rule
/// grows by [`grown`]) are too short for the graph fill to bend one way: the asked setbacks
/// grow unheld to the least scale on the thousandths grid that certifies, and the corner is
/// refused naming it, the rule's own growth (the pin's `SetbackTooShort` `ConvexFill`).
/// Asked at the setbacks it names, the corner is filled.
#[test]
fn asked_setbacks_too_short_for_a_convex_fill_name_the_scale_that_builds() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let k = grown(&body, &asks, &BlendOptions::default());
    assert!(k > 1.0, "{k}");
    let at = |scale: f64| BlendOptions {
        setbacks: [(x, 3.25), (y, 3.5), (z, 4.5)]
            .map(|(edge, d)| SetBack {
                edge,
                vertex: None,
                distance: mm(scale * d),
            })
            .to_vec(),
        ..BlendOptions::default()
    };
    let err = run(&body, &asks, &at(1.0)).unwrap_err();
    let InsertError::Fill {
        cause:
            FillError::SetbackTooShort {
                builds: Some(builds),
                why: TooShortWhy::ConvexFill,
            },
        ..
    } = err
    else {
        panic!("{err:?}")
    };
    assert_eq!(builds, k);
    assert_eq!(err.kind(), ErrorKind::Refused);
    let made = run(&body, &asks, &at(builds)).unwrap();
    sound(&made.done.body);
    assert_eq!(made.fills().len(), 1);
}

/// A setback asked at a vertex where its one round only ends (the block's corner, the x edge
/// alone rounded or chamfered) has no corner to set back. The pin refuses it as the caller's
/// argument (`arguments_are_checked_before_the_kernel`, PF1372); under the 12-12
/// pick-warnings ruling (row PF3126) scx builds the blend as if it were not asked, however
/// long, and names it ([`NotHonoured::SetbackAtRoundEnd`]), never leaving it unread in
/// silence. A setback with no vertex is read only where a corner is set back, so the same
/// round with one builds.
#[test]
fn a_setback_where_its_round_only_ends_is_named_and_the_round_built() {
    let body = block();
    let [x, _, _] = corner_edges(&body);
    let corner = body
        .vertices()
        .find(|v| (v.point() - p(10.0, 10.0, 10.0)).length() < 1e-9)
        .unwrap()
        .id();
    let chamfer = BlendAsk {
        edges: vec![x],
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    for (a, distance) in [(ask(vec![x], 1.0), 50.0), (chamfer, 1.0)] {
        let at = BlendOptions {
            setbacks: vec![SetBack {
                edge: x,
                vertex: Some(corner),
                distance: mm(distance),
            }],
            ..BlendOptions::default()
        };
        let made = run(&body, core::slice::from_ref(&a), &at).unwrap();
        sound(&made.done.body);
        let named: Vec<_> = made
            .done
            .report
            .warnings
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
            .collect();
        assert_eq!(named.len(), 1, "{named:?}");
        assert_eq!(named[0].entity, Entity::Edge(x));
        assert_eq!(
            named[0].kind,
            WarningKind::PickNotHonoured {
                why: NotHonoured::SetbackAtRoundEnd { vertex: corner }
            }
        );
        let plain = run(&body, core::slice::from_ref(&a), &BlendOptions::default()).unwrap();
        let (v, w) = (vol(&made.done.body), vol(&plain.done.body));
        assert!((v - w).abs() < 1e-9 * w, "{v} vs {w}");
    }
    let anywhere = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(2.0),
        }],
        ..BlendOptions::default()
    };
    let b = run(&body, &[ask(vec![x], 1.0)], &anywhere).unwrap();
    sound(&b.done.body);
    let want = 1000.0 - (1.0 - FRAC_PI_4) * 10.0;
    assert!((vol(&b.done.body) - want).abs() < 1e-9 * want);
}

/// The pin app's r5 box corner (`a_setback_not_past_the_radius_is_refused_naming_the_least`,
/// #28329 and #28330): the 60 x 40 x 20 box, r5 rounds on the three edges at `(60, 40, 20)`.
///
/// - A setback asked at 2 or 5 does not reach past where the rounds' rails cross, 5 along
///   each edge (at the crossing they would cross at their ends): refused naming the crossing,
///   before any fill (the pin's `RailsCross`).
/// - Just past it (5.000005) and at 5.5 it is refused as too short for the graph fill to bend
///   one way, naming the scale of it that builds, at most twice the one asked
///   (`SetbackTooShort` `ConvexFill`); asked at the setback it names, the corner builds.
///   5.5 names 5.9345, as the pin. 5.000005 names 5.935005935, where the pin names 5.940941:
///   its traced rounds' fill is not certified at 5.935005935 (docs/12
///   `setback-least-on-traced-rounds`); scx's exact rounds' fill is.
/// - The bodies the pin builds (at 5.9345 and 5.940941) match its volumes (probed at
///   ba1011fe0d) to 1e-9.
#[test]
fn a_setback_just_past_the_rails_crossing_names_one_its_real_fill_builds() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = made::block(&frame, [mm(60.0), mm(40.0), mm(20.0)], &Document::default())
        .unwrap()
        .body;
    let edges = [
        p(30.0, 40.0, 20.0),
        p(60.0, 20.0, 20.0),
        p(60.0, 40.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    let asks = [ask(edges.to_vec(), 5.0)];
    let at = |d: f64| BlendOptions {
        setbacks: edges
            .map(|edge| SetBack {
                edge,
                vertex: None,
                distance: mm(d),
            })
            .to_vec(),
        ..BlendOptions::default()
    };
    for asked in [2.0, 5.0] {
        let err = run(&body, &asks, &at(asked)).unwrap_err();
        let InsertError::Fill {
            cause: FillError::Hole(HoleError::Setback(SetbackError::TooShort { least, .. })),
            ..
        } = err
        else {
            panic!("setback {asked}: {err:?}")
        };
        assert!(
            (least.mm() - 5.0).abs() < 1e-9,
            "setback {asked}: {least:?}"
        );
        assert_eq!(err.kind(), ErrorKind::Refused);
    }
    // the pin refuses 5.935005935 (no figure); at 5.9345 it builds this volume
    for (asked, scale, pin) in [
        (5.000_005, 1.187, None),
        (5.5, 1.079, Some(47_374.286_104_309)),
    ] {
        let err = run(&body, &asks, &at(asked)).unwrap_err();
        let InsertError::Fill {
            cause:
                FillError::SetbackTooShort {
                    builds: Some(builds),
                    why: TooShortWhy::ConvexFill,
                },
            ..
        } = err
        else {
            panic!("setback {asked}: {err:?}")
        };
        assert_eq!(err.kind(), ErrorKind::Refused);
        assert_eq!(builds, scale, "setback {asked}");
        let made = run(&body, &asks, &at(builds * asked)).unwrap();
        sound(&made.done.body);
        assert_eq!(made.fills().len(), 1);
        if let Some(pin) = pin {
            let v = vol(&made.done.body);
            assert!(
                (v - pin).abs() < 1e-9 * pin,
                "setback {asked}: {v} vs {pin}"
            );
        }
    }
    // the setback the pin names for 5.000005 builds too; the pin's volume is 47372.610212906, its
    // fill of degree 8 where scx's is of 9 (row PF8801)
    let made = run(&body, &asks, &at(5.940_941)).unwrap();
    sound(&made.done.body);
    let v = vol(&made.done.body);
    assert!((v - 47_375.591_127_658).abs() < 1e-9 * v, "{v}");
}

/// Rows `PF6266`, `PF6111`: the corner's edge on the top is kept only where the trimmed face
/// holds it, on planes and on their NURBS twin alike. With rounds of 1 set back `s` it runs from
/// `(10 - s, 9)` to `(9, 10 - s)`, its middle at `9 - (s - 1) / 4` in x and y. A pocket 0.4
/// wide there cuts it, and is refused; one 2 mm further in is clear, and the twin's body is the
/// planes'.
#[test]
fn a_pocket_under_the_corner_s_edge_is_refused_on_planes_and_on_their_nurbs_twin() {
    let block = block();
    let opts = |b: &Brep| {
        let set = |e: &EdgeId| SetBack {
            edge: *e,
            vertex: None,
            distance: mm(3.0),
        };
        BlendOptions {
            setbacks: corner_edges(b).iter().map(set).collect(),
            ..BlendOptions::default()
        }
    };
    let asks = |b: &Brep| corner_edges(b).map(|e| ask(vec![e], 1.0));
    let s = 3.0 * grown(&block, &asks(&block), &opts(&block));
    let pocketed = |at: f64| {
        let frame = Frame::new(
            p(at - 0.2, at - 0.2, 9.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let doc = Document::default();
        let cut = made::block(&frame, [mm(0.4), mm(0.4), mm(1.0)], &doc)
            .unwrap()
            .body;
        let mut cx = scx_brep::op::PlainCx::new();
        scx_boolean::boolean(
            &block,
            &cut,
            scx_boolean::BooleanOp::Subtract,
            &mut cx.cx(&doc),
        )
        .unwrap()
        .body
    };
    let middle = 9.0 - (s - 1.0) / 4.0;
    for (at, clear) in [(middle, false), (middle - 2.0, true)] {
        let planes = pocketed(at);
        let twin = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        let built = [&planes, &twin].map(|b| run(b, &asks(b), &opts(b)));
        println!(
            "s {s}, pocket at {at}: {:?}",
            built.each_ref().map(|r| r
                .as_ref()
                .map(|b| vol(&b.done.body))
                .map_err(ToString::to_string))
        );
        if !clear {
            assert!(built.iter().all(Result::is_err), "pocket at {at}");
            continue;
        }
        let [a, b] = built.map(|r| r.unwrap().done.body);
        for body in [&a, &b] {
            sound(body);
            let mut cx = scx_brep::op::PlainCx::new();
            let doc = Document::default();
            let report = scx_check::check(body, &mut cx.cx(&doc), Scope::Full).unwrap();
            assert!(report.list.is_empty(), "{:?}", report.list);
        }
        assert_eq!(a.faces().len(), b.faces().len());
        // the surface's area is under 600, the block's
        let within = 600.0 * Document::default().resolution().approx().mm();
        assert!((vol(&a) - vol(&b)).abs() <= within);
    }
}
