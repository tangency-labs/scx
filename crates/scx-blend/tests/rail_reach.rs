// Written for solidcorex. Apache-2.0.
//! Setback growth beside a curved face bounded by a far corner's cut on a round's rail
//! (#13647; the pin's `issue_2343_curved_setback.rs`), against closed forms.
//!
//! A far corner whose rounds' rails cut a round of the setback corner short of its edge's far
//! end gives that round a rail reach: the arc length from the vertex to the cut's foot on the
//! edge, less the fit margin (a thousand of the edge's accuracies). Rule setbacks grow up to
//! it; asked ones are held there. Where it holds them below twice their size and no fill up to
//! there certifies, the corner is refused naming the reach
//! (`FillError::SetbackUncertifiedWithinRails`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, FillError, InsertError, SetBack, Size, TooShortWhy, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Scope};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// The frame at `o`, up z, its x axis (a cylinder's seam) along `x`.
fn up(o: Point3, x: Vec3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap()
}

fn block(at: Point3, size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&up(at, Vec3::new(1.0, 0.0, 0.0)), size.map(mm), cx))
        .unwrap()
        .body
}

/// The pin's `double_d_prism` about the origin: the cylinder of radius `rr` about the z axis
/// cut by the flats `y = -d`, `y = d` and the back `x = x_back`, from `z = 0` up `hh`. Its arc
/// runs from `V = (x_end, -d)` to `W = (x_end, d)`, `x_end = sqrt(rr² - d²)`.
fn double_d_prism(rr: f64, d: f64, x_back: f64, hh: f64) -> Brep {
    // the seam at -x, away from the arc
    let c = with_cx(|cx| {
        scx_make::cylinder(
            &up(p(0.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)),
            mm(rr),
            mm(hh),
            cx,
        )
    })
    .unwrap()
    .body;
    let slab = block(p(x_back, -d, -1.0), [rr + 1.0 - x_back, 2.0 * d, hh + 2.0]);
    with_cx(|cx| boolean(&c, &slab, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The pin's `box_minus_cylinder`, moved by `o` along each axis: the box `[x_min, 40] x [0, 40] x [0, 20]` less the upright
/// cylinder of radius 20 about `(40, 40)`: its top corner `V = (20, 40, 20)` where the top,
/// the flat `y = 40` and the concave cylinder meet, the top's straight edge running back
/// `20 - x_min` to `x = x_min`.
fn box_minus_cylinder(o: f64, x_min: f64) -> Brep {
    let b = block(p(o + x_min, o, o), [40.0 - x_min, 40.0, 20.0]);
    let c = with_cx(|cx| {
        scx_make::cylinder(
            &up(p(o + 40.0, o + 40.0, o - 2.0), Vec3::new(1.0, 0.0, 0.0)),
            mm(20.0),
            mm(24.0),
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&b, &c, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=256 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 256.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 1e-2, "no edge at {q:?}");
    best.1.unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-6)
        .expect("a vertex there")
        .id()
}

fn asks(edges: &[EdgeId], radii: &[f64]) -> Vec<BlendAsk> {
    edges
        .iter()
        .zip(radii)
        .map(|(&e, &r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

/// One setback `d` asked along each of `edges` at `v`.
fn asked_at(edges: &[EdgeId], v: VertexId, d: f64) -> BlendOptions {
    BlendOptions {
        setbacks: edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(v),
                distance: mm(d),
            })
            .collect(),
        ..BlendOptions::default()
    }
}

/// The fit margin of edge `e`: a thousand of its accuracies, at least the body's zone.
fn margin(body: &Brep, e: EdgeId) -> f64 {
    let zone = body.resolution().zone().mm();
    let edge = body.edge(e).unwrap();
    1000.0
        * edge
            .accuracy()
            .map_or(zone, |r| r.acc.reveal_length().mm().max(zone))
}

fn blended(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    with_cx(|cx| {
        let out = blend_with(body, asks, opts, cx)?.done.body;
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        Ok(out)
    })
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// The reach a refusal names at `v`, which must be the rails' refusal.
fn reach_of(made: Result<Brep, InsertError>, v: VertexId) -> f64 {
    match made {
        Err(InsertError::Fill {
            vertex,
            cause: FillError::SetbackUncertifiedWithinRails { reach },
        }) if vertex == v => reach.mm(),
        other => panic!(
            "expected the rails' refusal at {v:?}, got {:?}",
            other.map(|_| ())
        ),
    }
}

/// The pin's `curved_setback_growth_uncertified_within_rail_reach_is_refused_as_data`, on
/// `box_minus_cylinder`: the top's straight edge from `V` runs back `20 - x_min` to the square
/// back edge, rounded `r_far`, whose rail on the top cuts the straight edge's round at
/// `L_cut = 20 - x_min - r_far` from `V`. Asked 4 (`x_min` 14, radii 2, 2, 2 and 1:
/// `L_cut` 5), at the origin and 1000 from it, and the rule's setbacks (`x_min` 16.5, radii
/// 1, 1.5, 2 and 0.5: `L_cut` 3), each grow to the reach, `L_cut` less the margin, below twice
/// them, and no fill certifies there: refused naming that reach. The pin's marked-corner door
/// asks the same setback by another call; scx has the one.
#[test]
fn growth_held_by_a_far_cut_on_a_straight_edge_is_refused_naming_the_reach() {
    for (o, x_min, radii, asked) in [
        (0.0, 14.0, [2.0, 2.0, 2.0, 1.0], Some(4.0)),
        (1000.0, 14.0, [2.0, 2.0, 2.0, 1.0], Some(4.0)),
        (0.0, 16.5, [1.0, 1.5, 2.0, 0.5], None),
    ] {
        let body = box_minus_cylinder(o, x_min);
        let c45 = fmath::cos(core::f64::consts::FRAC_PI_4);
        let edges: Vec<EdgeId> = [
            p(o + 0.5 * (x_min + 20.0), o + 40.0, o + 20.0),
            p(o + 20.0, o + 40.0, o + 10.0),
            p(o + 40.0 - 20.0 * c45, o + 40.0 - 20.0 * c45, o + 20.0),
            p(o + x_min, o + 20.0, o + 20.0),
        ]
        .iter()
        .map(|&q| edge_at(&body, q))
        .collect();
        let v = vertex_at(&body, p(o + 20.0, o + 40.0, o + 20.0));
        let opts = asked.map_or_else(BlendOptions::default, |d| asked_at(&edges[..3], v, d));
        let want = (20.0 - x_min - radii[3]) - margin(&body, edges[0]);
        let reach = reach_of(blended(&body, &asks(&edges, &radii), &opts), v);
        // the edge's length is certified from its lower side, to its zone
        let zone = body.resolution().zone().mm();
        assert!(
            reach <= want + 1e-12 * (1.0 + o) && want - reach <= zone,
            "{o} {x_min}: reach {reach:.12} against {want:.12}"
        );
    }
}

/// The pin's `double_d_prism` setback corner at `V`: the near flat's top edge, the upright and
/// the arc rounded 1, 1.5 and 2, and the far flat's top edge `r_far`, which mitres the arc's
/// round at `W`: the arc's top rail `rho = 28` meets the far round's `y = 2.5 - r_far` at
/// `phi = asin((2.5 - r_far) / 28)`, its foot `L_cut = 30 (alpha + phi)` along the arc from
/// `V` (`alpha = asin(2.5 / 30)`). The rail reach is `L_cut` less the arc's margin.
struct DoubleD {
    body: Brep,
    edges: Vec<EdgeId>,
    asks: Vec<BlendAsk>,
    v: VertexId,
    reach: f64,
}

impl DoubleD {
    fn new(r_far: f64) -> Self {
        let (rr, d, x_back, hh) = (30.0_f64, 2.5_f64, 20.0, 15.0);
        let x_end = (rr * rr - d * d).sqrt();
        let x_pick = 0.5 * (x_back + x_end);
        let body = double_d_prism(rr, d, x_back, hh);
        let edges: Vec<EdgeId> = [
            p(x_pick, -d, hh),
            p(x_end, -d, 0.5 * hh),
            p(rr, 0.0, hh),
            p(x_pick, d, hh),
        ]
        .iter()
        .map(|&q| edge_at(&body, q))
        .collect();
        let asks = asks(&edges, &[1.0, 1.5, 2.0, r_far]);
        let v = vertex_at(&body, p(x_end, -d, hh));
        let l_cut = rr * (fmath::asin(d / rr) + fmath::asin((d - r_far) / (rr - 2.0)));
        let reach = l_cut - margin(&body, edges[2]);
        Self {
            body,
            edges,
            asks,
            v,
            reach,
        }
    }

    fn asked(&self, d: f64) -> Result<Brep, InsertError> {
        blended(
            &self.body,
            &self.asks,
            &asked_at(&self.edges[..3], self.v, d),
        )
    }

    /// Asked `d`, the body builds with the pin's counts (16 faces, 39 edges, 25 vertices):
    /// the corner at `V` is filled, and the far mitre at `W` turns the arc's round (2, a
    /// torus) and the far round (`r_far`, a cylinder): their side rails reach the upright
    /// edge `r_far - 2` apart, so the deeper far round runs on and is cut by the shallower
    /// round's side face, the cylinder (marched, PF1172).
    fn builds_at_v(&self, d: f64) {
        match self.asked(d) {
            Ok(b) => assert_eq!(counts(&b), (16, 39, 25)),
            Err(e) => panic!("asked {d}: {e:?}"),
        }
    }

    /// The setback a too-short refusal of `d` names.
    fn named(&self, d: f64) -> f64 {
        match self.asked(d) {
            Err(InsertError::Fill {
                vertex,
                cause:
                    FillError::SetbackTooShort {
                        builds: Some(k),
                        why: TooShortWhy::ConcaveFill,
                    },
            }) if vertex == self.v => k * d,
            other => panic!("expected too short at {d}, got {:?}", other.map(|_| ())),
        }
    }
}

/// The pin's `curved_setback_asked_growth_bounded_by_arc_rail_reach_names_and_builds`, its
/// first half: with the far round at 2.5 the arc's cut is at `L_cut = 30 alpha = 2.502903`,
/// so asked 2.2 grows within the reach (`2.2 < 2.2176 < reach < 4.4`) to the least scale that
/// certifies and is refused naming it; asked at it, the corner at `V` is filled
/// (`DoubleD::builds_at_v`).
#[test]
fn asked_growth_within_an_arc_rail_reach_names_the_setback_that_builds() {
    let at_2_5 = DoubleD::new(2.5);
    let named = at_2_5.named(2.2);
    assert!(
        named > 2.2 && named <= at_2_5.reach,
        "named {named} outside (2.2, {}]",
        at_2_5.reach
    );
    at_2_5.builds_at_v(named);
}

/// The same pin test's second half (a test of its own so the two run in parallel, PF1615):
/// with the far round at 2.758 the reach (about 2.21647) falls between the least setback that
/// certifies (about 2.21585) and the next step of the grid of thousandths of 2.18 above it:
/// the growth from 2.18 is held there, names the reach itself, and asked there the corner at
/// `V` is filled.
#[test]
fn asked_growth_held_at_an_arc_rail_reach_names_the_reach_and_builds() {
    let held = DoubleD::new(2.758);
    let named = held.named(2.18);
    let zone = held.body.resolution().zone().mm();
    assert!(
        named <= held.reach + 1e-12 && held.reach - named <= zone,
        "named {named:.12} against the reach {:.12}",
        held.reach
    );
    held.builds_at_v(named);
}

/// The pin's `curved_setback_asked_growth_uncertified_within_arc_rail_reach_is_refused`: with
/// the far round at 2.78 the arc's cut moves to `L_cut = 2.202903`, below the least setback
/// that certifies, so asked 2.18 is refused naming the arc-length reach.
#[test]
fn asked_growth_uncertified_within_an_arc_rail_reach_is_refused_naming_it() {
    let tight = DoubleD::new(2.78);
    let reach = reach_of(tight.asked(2.18), tight.v);
    let zone = tight.body.resolution().zone().mm();
    assert!(
        reach <= tight.reach + 1e-12 && tight.reach - reach <= zone,
        "reach {reach:.12} against {:.12}",
        tight.reach
    );
}

/// The pin's `curved_setback_auto_growth_bounded_by_rail_reach_builds`: the double D of half
/// width 10 with its back at 24, 10 high, the near flat's top edge, the upright, the arc and
/// the back's top edge rounded 1, 1.5, 2 and 1. The flat's top edge is 4.284271 long and the
/// back round cuts its round at 3.284271 from `V`; the rule's setbacks grow (to about 2.09)
/// within that reach and the corner builds with the pin's counts (16 faces, 38 edges, 24
/// vertices).
#[test]
fn rule_growth_within_a_rail_reach_builds() {
    let (rr, d, x_back, hh) = (30.0_f64, 10.0_f64, 24.0, 10.0);
    let x_end = (rr * rr - d * d).sqrt();
    let x_pick = 0.5 * (x_back + x_end);
    let body = double_d_prism(rr, d, x_back, hh);
    let edges: Vec<EdgeId> = [
        p(x_pick, -d, hh),
        p(x_end, -d, 0.5 * hh),
        p(rr, 0.0, hh),
        p(x_back, 0.0, hh),
    ]
    .iter()
    .map(|&q| edge_at(&body, q))
    .collect();
    let out = blended(
        &body,
        &asks(&edges, &[1.0, 1.5, 2.0, 1.0]),
        &BlendOptions::default(),
    )
    .unwrap();
    assert_eq!(counts(&out), (16, 38, 24));
}
