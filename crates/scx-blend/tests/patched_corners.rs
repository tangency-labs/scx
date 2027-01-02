// Written for solidcorex. Apache-2.0.
//! Row `PF8800`: [`scx_blend::blend_patched`] and [`scx_blend::blend_patched_sizes`] on the
//! corners of a box, three edges each rounded 2. A setback named is typed back in as it is
//! printed and has to build.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, CornerPatchSpec, JumpBasis, OpenError, PatchedError, SetBack, Size,
    blend_open, blend_patched, blend_patched_sizes, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_repair::{Continuity, RepairError, patch_loop};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const R: f64 = 2.0;
/// The limit SolidCraft asks: a two-hundredth of the rounds' curvature.
const SPEC: CornerPatchSpec = CornerPatchSpec {
    continuity: Continuity::G2,
    most_reported_jump: Some(0.005 / R),
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A box with the corners asked: the top edge at `x = 60` with the upright and the top edge
/// along x at its end `y = depth`, and at its end `y = 0` too where `both`.
struct Case {
    body: Brep,
    asks: Vec<BlendAsk>,
    corners: Vec<VertexId>,
}

fn case(depth: f64, both: bool) -> Case {
    let body = made::block(
        &Frame::WORLD,
        [mm(60.0), mm(depth), mm(20.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let edge = |q: Point3| -> EdgeId {
        body.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let mut edges = vec![edge(Point3::new(60.0, depth / 2.0, 20.0))];
    let mut corners = Vec::new();
    for y in [depth, 0.0].into_iter().take(1 + usize::from(both)) {
        edges.push(edge(Point3::new(30.0, y, 20.0)));
        edges.push(edge(Point3::new(60.0, y, 10.0)));
        let v = body
            .vertices()
            .find(|v| (v.point() - Point3::new(60.0, y, 20.0)).length() < 1e-9);
        corners.push(v.unwrap().id());
    }
    let asks = edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(R)),
            section: Section::Circle,
        })
        .collect();
    Case {
        body,
        asks,
        corners,
    }
}

impl Case {
    /// `s` asked along every rounded edge at each corner.
    fn set_back(&self, s: f64) -> BlendOptions {
        let mut setbacks = Vec::new();
        for &v in &self.corners {
            for a in &self.asks {
                let edge = a.edges[0];
                if self.body.edge(edge).unwrap().ends().contains(&v) {
                    setbacks.push(SetBack {
                        edge,
                        vertex: Some(v),
                        distance: mm(s),
                    });
                }
            }
        }
        BlendOptions {
            setbacks,
            ..BlendOptions::default()
        }
    }
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A setback as it is printed, to six places, and typed back in.
fn retyped(sets: &[SetBack]) -> Vec<SetBack> {
    sets.iter()
        .map(|s| SetBack {
            distance: mm(format!("{:.6}", s.distance.mm()).parse().unwrap()),
            ..*s
        })
        .collect()
}

/// The setback named for the corner is not the one its opening needs, which the patch refuses,
/// and builds a sound solid typed back in.
#[test]
fn a_setback_named_for_a_patched_corner_builds_as_printed() {
    let c = case(40.0, false);
    // no thousandth of it is a whole thousandth of a millimetre
    let opts = c.set_back(2.137);
    let short = with_cx(|cx| {
        let asked = blend_patched(&c.body, &c.asks, &opts, &SPEC, cx);
        assert!(
            matches!(asked, Err(PatchedError::Open(OpenError::Blend(_)))),
            "{asked:?}"
        );
        blend_patched_sizes(&c.body, &c.asks, &opts, &SPEC, cx).unwrap()
    });
    let [corner] = short.as_slice() else {
        panic!("{short:?}");
    };
    assert_eq!(corner.vertex, c.corners[0]);
    let builds = corner.builds.as_deref().unwrap();
    assert_eq!(corner.jump.unwrap().basis, JumpBasis::Sampled);
    assert_eq!(builds.len(), 3);
    println!("named {:?}", builds[0].distance);
    let typed = retyped(builds);
    assert_eq!(typed, builds, "the size printed is the size built");
    let opts = BlendOptions {
        setbacks: typed,
        ..BlendOptions::default()
    };
    with_cx(|cx| {
        let got = blend_patched(&c.body, &c.asks, &opts, &SPEC, cx).unwrap();
        let report = scx_check::check(&got.done.body, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        assert!(report.list.is_empty(), "{report:?}");
        assert_eq!((got.made.len(), got.patches.len()), (3, 1));
        // the same corner filled by the blend's own patch: between the same rounds and faces
        let own = blend_with(&c.body, &c.asks, &opts, cx).unwrap();
        let (a, b) = (vol(&got.done.body), vol(&own.done.body));
        assert!((a - b).abs() < 0.5, "{a} {b}");
        // and it needs no size named
        let none = blend_patched_sizes(&c.body, &c.asks, &opts, &SPEC, cx).unwrap();
        assert!(none.is_empty(), "{none:?}");
    });
}

/// Two short corners on one edge are both named, and build together.
#[test]
fn two_short_corners_are_named_together() {
    let c = case(40.0, true);
    let short =
        with_cx(|cx| blend_patched_sizes(&c.body, &c.asks, &c.set_back(2.2), &SPEC, cx).unwrap());
    let mut named: Vec<VertexId> = short.iter().map(|s| s.vertex).collect();
    named.sort_unstable();
    let mut both = c.corners.clone();
    both.sort_unstable();
    assert_eq!(named, both);
    let setbacks: Vec<SetBack> = short
        .iter()
        .flat_map(|s| retyped(s.builds.as_deref().unwrap()))
        .collect();
    assert_eq!(setbacks.len(), 6);
    let opts = BlendOptions {
        setbacks,
        ..BlendOptions::default()
    };
    with_cx(|cx| {
        let got = blend_patched(&c.body, &c.asks, &opts, &SPEC, cx).unwrap();
        assert_eq!(got.patches.len(), 2);
        for p in &got.patches {
            assert!(!p.patch.faces.is_empty());
            for &f in &p.patch.faces {
                assert!(got.done.body.face(f).is_some(), "{p:?}");
            }
            // every join, the first patch's too, lies between its two faces in the result
            assert!(!p.patch.joins.is_empty());
            assert!(p.patch.joins.is_sorted_by_key(|j| j.edge));
            for (j, inner) in (p.patch.joins.iter().map(|j| (j, false)))
                .chain(p.patch.inner.iter().map(|j| (j, true)))
            {
                let mut beside: Vec<_> = (got.done.body.edge(j.edge).unwrap().uses())
                    .map(|u| u.face().id())
                    .collect();
                let mut named = j.faces.to_vec();
                beside.sort_unstable();
                named.sort_unstable();
                assert_eq!(beside, named, "{j:?}");
                assert!(p.patch.faces.contains(&j.faces[0]), "{j:?}");
                assert_eq!(p.patch.faces.contains(&j.faces[1]), inner, "{j:?}");
            }
        }
        let report = scx_check::check(&got.done.body, cx, Scope::Import).unwrap();
        assert!(report.list.is_empty(), "{report:?}");
    });
}

/// Setbacks at both ends of an edge that has no room for both raised: none is named. Each
/// needs over 2.37 (its opening alone), and 4.6 is less than two of them.
#[test]
fn corners_that_have_no_room_together_are_named_no_setback() {
    let c = case(4.6, true);
    let short =
        with_cx(|cx| blend_patched_sizes(&c.body, &c.asks, &c.set_back(2.2), &SPEC, cx).unwrap());
    assert!(!short.is_empty());
    for s in &short {
        assert_eq!(s.builds, None, "{s:?}");
    }
}

/// The curvature limit binds at the patch's own largest miss.
#[test]
fn a_patch_over_the_curvature_limit_is_refused() {
    let c = case(40.0, false);
    let opts = c.set_back(3.0);
    let run = |most: Option<f64>| {
        let spec = CornerPatchSpec {
            most_reported_jump: most,
            ..SPEC
        };
        with_cx(|cx| blend_patched(&c.body, &c.asks, &opts, &spec, cx))
    };
    let free = run(None).unwrap();
    let miss = free.patches[0].patch.matched.as_ref().unwrap().curvature;
    assert!(miss > 0.0);
    assert!(run(Some(miss * (1.0 + 1e-9))).is_ok());
    match run(Some(miss * (1.0 - 1e-9))) {
        Err(PatchedError::Jump { vertex, jump, .. }) => {
            assert_eq!((vertex, jump.jump), (c.corners[0], miss));
            // read at stations: the answer says so
            assert_eq!(jump.basis, JumpBasis::Sampled);
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(free.patches[0].jump.unwrap().jump, miss);
    for bad in [f64::NAN, f64::INFINITY, -1e-9] {
        let e = run(Some(bad)).unwrap_err();
        assert!(matches!(e, PatchedError::MostJump { .. }), "{e:?}");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
}

/// The patch comes from the picked edges that meet at its corner, and the corner.
#[test]
fn a_patch_is_recorded_as_made_from_its_corner_s_picked_edges() {
    let c = case(40.0, true);
    let got = with_cx(|cx| blend_patched(&c.body, &c.asks, &c.set_back(3.0), &SPEC, cx).unwrap());
    assert_eq!(got.patches.len(), 2);
    for p in &got.patches {
        let mut from: Vec<Origin> = c
            .asks
            .iter()
            .map(|a| a.edges[0])
            .filter(|&e| c.body.edge(e).unwrap().ends().contains(&p.vertex))
            .map(Origin::Edge)
            .collect();
        assert_eq!(from.len(), 3);
        from.push(Origin::Vertex(p.vertex));
        for &f in &p.patch.faces {
            let origins = got.done.changes.faces.origins(f).unwrap();
            assert_eq!(origins.as_slice().len(), 4, "{origins:?}");
            assert!(from.iter().all(|&o| origins.contains(o)), "{origins:?}");
        }
    }
}

/// A set stop token ends the search.
#[test]
fn a_cancelled_search_names_nothing() {
    let c = case(40.0, false);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_patched_sizes(&c.body, &c.asks, &c.set_back(2.2), &SPEC, &mut cx);
    assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
}

/// Too small a budget is told as that, whether it runs out on the setbacks asked (2.5 builds)
/// or while they are raised (2.4 is refused within it), and never as sizes or as none.
/// The opening takes most of it: that the patch tells a small budget too is asked of it alone
/// ([`a_patch_out_of_budget_is_not_off_its_edges`]).
#[test]
fn a_search_out_of_budget_names_nothing() {
    let c = case(40.0, false);
    for (asked, blend, limits) in [
        (2.5, ErrorKind::Exhausted, &[4_400, 6_100, 16_000][..]),
        // refused on about 85,400 units since a blend pays for the splits at its flat corner (PF14262),
        // and a search from there builds from about 93,200
        (2.4, ErrorKind::Unsupported, &[87_000, 91_000]),
        // the fills tried pay by their size: 345,440 units before 2.3 is refused, 382,736 for 2.2. Each
        // build has the whole budget, so with that much the search finds its setbacks
        (2.3, ErrorKind::Exhausted, &[50_000, 80_000]),
        (2.2, ErrorKind::Exhausted, &[80_000]),
    ] {
        for &limit in limits {
            let doc = Document::default();
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let once = blend_patched(&c.body, &c.asks, &c.set_back(asked), &SPEC, &mut cx);
            assert_eq!(once.unwrap_err().kind(), blend, "{asked} {limit}");
            let got = blend_patched_sizes(&c.body, &c.asks, &c.set_back(asked), &SPEC, &mut cx);
            assert_eq!(
                got.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{asked} {limit}"
            );
        }
    }
}

/// The patch on the opened corner, on a budget of its own: whatever part of its work the budget ends
/// in, the patch says so. A distance from an edge that is not settled is no patch off its edges (row
/// `PF9063`).
#[test]
fn a_patch_out_of_budget_is_not_off_its_edges() {
    let c = case(40.0, false);
    let opened = with_cx(|cx| blend_open(&c.body, &c.asks, &c.set_back(2.5), cx).unwrap());
    let edges: Vec<EdgeId> = opened.holes[0].edges.iter().map(|e| e.edge).collect();
    let patch = |limit: u64| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = &opened.done.body;
        let got = patch_loop(body, &edges, Continuity::G2, &[], 0.0, &mut cx);
        got.map(|p| p.done.report.work)
    };
    let whole = patch(u64::MAX).unwrap();
    // from 310 units on the distances from the edges are measured. The patch reports the work of steps
    // that have the budget each to itself, so a little less than that can build it: as it is without
    // a limit
    let parts = (0..12).map(|k| whole * k / 12);
    for limit in [0, 310, 1_000].into_iter().chain(parts) {
        match patch(limit) {
            Err(RepairError::Exhausted { .. }) => {}
            Ok(work) if 2 * limit > whole => assert_eq!(work, whole, "{limit}"),
            got => panic!("{limit} of {whole}: {got:?}"),
        }
    }
    assert_eq!(patch(whole).unwrap(), whole);
}
