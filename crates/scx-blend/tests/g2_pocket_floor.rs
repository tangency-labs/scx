// Written for solidcorex. Apache-2.0.
//! #506. Cut the outline left by the top round. A circle fitted to that outline
//! would erase the very variation in curvature that matters at the floor.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use crate::sc::b3::edge_near;
use crate::sc::b5::{blend_sampled, full_clean_sampled, g2_ask, round_ask, with_settings};
use crate::sc::{block, chain, edge_at, mm, p2};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Proofs, Scratch, Settings};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Measure};
use scx_make::{Span, extrude_joined};
use scx_mass::{MassSpec, RelAccuracy, edge_length, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};
use scx_surface::Surface;

const RADII: [f64; 8] = [1.5, 1.6, 1.7, 1.8, 1.86, 1.9, 1.96, 1.98];

fn flat(body: &Brep, z: f64) -> Face<'_> {
    let mut faces = body.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if (p.frame().origin().z - z).abs() < 1e-9 && p.frame().z().z.abs() > 0.99)
    });
    let face = faces.next().expect("flat face at the requested height");
    assert!(faces.next().is_none());
    assert_eq!(face.loops().len(), 1);
    face
}

fn blank(g2: bool) -> Brep {
    let b = block([-30., -30., 0.], [60., 60., 24.]);
    let edges =
        [[30., 30.], [30., -30.], [-30., 30.], [-30., -30.]].map(|[x, y]| edge_at(&b, [x, y, 12.]));
    let b = blend_sampled(&b, &[round_ask(edges.to_vec(), 8.)]).expect("uprights");
    let rim = chain(&b, &[edge_at(&b, [0., -30., 24.])]);
    assert_eq!(rim.len(), 8);
    let ask = if g2 {
        g2_ask(rim, 6.)
    } else {
        round_ask(rim, 6.)
    };
    blend_sampled(&b, &[ask]).expect("top round")
}

// Read each trimmed edge in loop order. Keep the weights and join the Bezier
// spans of one spline into one extruded wall, even at an inserted knot.
fn cut_top(b: &Brep) -> Brep {
    let xy = |p: Point3| p2(p.x, p.y);
    let mut outer = Vec::new();
    let mut joins = Vec::new();
    for u in flat(b, 24.).uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("collapsed top edge")
        };
        let a = xy(u.start().point());
        let b = xy(u.end().point());
        let parts = match curve {
            Curve::Line(_) => vec![Segment::line(a, b)],
            Curve::Circle(c) => {
                let centre = xy(c.frame().origin());
                let sense = if (a - centre).cross(b - centre) > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                vec![Segment::arc(centre, a, b, sense)]
            }
            Curve::Nurbs(n) => {
                let n = n.trimmed(*interval).unwrap();
                let n = if u.sense() == Sense::Reversed {
                    n.reversed()
                } else {
                    n
                };
                let points = n.points().iter().map(|&[x, y, _]| [x, y]).collect();
                let planar = NurbsCurve::new(
                    n.knot_vector().clone(),
                    points,
                    n.weights().map(<[_]>::to_vec),
                )
                .unwrap();
                nurbs_segments(&planar).expect("top edge as exact profile segments")
            }
            _ => panic!("unexpected top edge {curve:?}"),
        };
        joins.extend((0..parts.len()).map(|i| i > 0));
        outer.extend(parts);
    }
    cut(b, outer, joins)
}

fn cut(b: &Brep, outer: Vec<Segment>, joins: Vec<bool>) -> Brep {
    let profile = Region::new(outer, vec![], b.resolution()).expect("pocket outline");
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let tool = with_settings(&settings, |cx| {
        extrude_joined(
            &profile,
            &[joins],
            &Frame::WORLD,
            Span::new(mm(14.), mm(24.)),
            cx,
        )
    })
    .expect("extruded top")
    .body;
    with_settings(&settings, |cx| boolean(b, &tool, BooleanOp::Subtract, cx))
        .expect("pocket cut")
        .body
}

fn checked_volume(b: &Brep, label: &str) -> f64 {
    full_clean_sampled(b, label);
    let mut regions = b.regions().filter(|r| r.is_solid());
    assert_eq!(regions.next().unwrap().shells().count(), 1);
    assert!(regions.next().is_none());
    assert!(b.edges().all(|e| e.fins().len() == 2));
    let holes: usize = b.faces().map(|f| f.loops().len() - 1).sum();
    assert_eq!(
        b.vertices().count() + b.faces().count(),
        b.edges().count() + 2 + holes
    );
    let m = mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-9).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{label}: {e}"));
    let i = m.inertia().unwrap();
    assert!(m.centroid().unwrap().is_finite());
    assert!(m.volume > 0.0 && m.area > 0.0);
    assert!(
        [
            m.mass(),
            m.area,
            m.error.volume,
            i.xx,
            i.yy,
            i.zz,
            i.xy,
            i.yz,
            i.zx
        ]
        .into_iter()
        .all(f64::is_finite)
    );
    m.volume
}

// Check the spatial edge and the lifts of both its trims. The normals on
// the support and on the fillet must both point towards the ball centre.
fn rail(body: &Brep, p: Point3, normal: Vec3) -> EdgeId {
    let zone = body.resolution().zone().mm();
    let id = edge_near(body, p, zone);
    let near =
        scx_bodyq::edge_closest_point(body, id, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
    for u in body.edge(id).unwrap().uses() {
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            panic!("collapsed rail")
        };
        let uv = curve.point(near.parameter);
        let q = u.face().surface().point(uv);
        assert!((q - p).length() < zone, "{id}: {q:?} vs {p:?}");
        let n = scx_bodyq::outward_normal(body, u.face().id(), uv)
            .unwrap()
            .unwrap();
        assert!((n - normal).length() < 1e-4, "{id}: {n:?} vs {normal:?}");
    }
    id
}

// A ball on a vertical wall touches it r above the old edge. Its floor
// contact is r along the inward normal. Check both on the new boundary.
fn contacts(before: &Brep, edges: &[EdgeId], after: &Brep, r: f64) {
    let floor = flat(after, 14.);
    for &id in edges {
        let EdgeShape::Curve { curve, interval } = before.edge(id).unwrap().shape() else {
            panic!("collapsed floor edge")
        };
        let j = curve.jet::<1>(interval.mid(), Approach::Above);
        let [v] = j.d;
        let mut inward = *Vec3::Z.cross(v).normalized().unwrap();
        if inward.dot(Point3::ORIGIN - j.point) < 0.0 {
            inward = -inward;
        }
        let foot = rail(after, j.point + inward * r, Vec3::Z);
        assert!(floor.uses().any(|u| u.edge().id() == foot));
        let wall = rail(after, j.point + Vec3::Z * r, inward);
        let strip = after
            .edge(foot)
            .unwrap()
            .fins()
            .find(|f| f.face != floor.id())
            .unwrap()
            .face;
        assert!(after.edge(wall).unwrap().fins().any(|f| f.face == strip));
    }
}

fn sweep(pocket: &Brep, radii: &[f64]) {
    let edges = chain(pocket, &[edge_at(pocket, [0., -24., 14.])]);
    assert_eq!(edges.len(), 8);
    assert_eq!(flat(pocket, 14.).uses().count(), edges.len());
    let mut perimeter = 0.0;
    for &id in &edges {
        perimeter += edge_length(
            pocket.edge(id).unwrap(),
            RelAccuracy::new(1e-10).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
    }
    let initial = checked_volume(pocket, "unrounded pocket");
    let mut previous = initial;
    let mut failures = Vec::new();
    for &r in radii {
        let rounded = match blend_sampled(pocket, &[round_ask(edges.clone(), r)]) {
            Ok(b) => b,
            Err(e) => {
                failures.push((r, e.to_string()));
                continue;
            }
        };
        let volume = checked_volume(&rounded, &format!("floor R{r}"));
        contacts(pocket, &edges, &rounded, r);
        assert!(volume > previous, "R{r}: {volume} after {previous}");
        // At distance s inwards the parallel perimeter is P - 2 pi s.
        // Integrate against r - sqrt(r² - (r-s)²) from 0 to r. Allow one
        // document zone on the swept quarter-circle surface.
        let gain = perimeter * (1. - PI / 4.) * r * r - 2. * PI * (5. / 6. - PI / 4.) * r * r * r;
        let allowance = pocket.resolution().zone().mm() * perimeter * PI * r / 2.;
        assert!(
            (volume - initial - gain).abs() < allowance,
            "R{r}: {volume} vs {initial} + {gain}"
        );
        previous = volume;
    }
    assert!(failures.is_empty(), "{failures:?}");
}

#[test]
fn floor_under_a_g2_round() {
    sweep(&cut_top(&blank(true)), &RADII);
}

#[test]
fn floor_under_a_circular_round() {
    sweep(&cut_top(&blank(false)), &RADII);
}

#[test]
fn the_actual_g2_corners_have_room_for_the_ball() {
    let b = blank(true);
    let zone = b.resolution().zone().mm();
    let mut sides = 0;
    let mut corners = 0;
    for u in flat(&b, 24.).uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            panic!("collapsed edge")
        };
        // A straight rail of a G2 patch can itself be stored as a spline.
        if curve.line_within(*interval, zone).is_some() {
            assert!(((u.end().point() - u.start().point()).length() - 44.).abs() < zone);
            sides += 1;
            continue;
        }
        assert!(matches!(curve, Curve::Nurbs(_)), "G2 corner: {curve:?}");
        let gap = 1e-4;
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let lo = curve
            .least(*interval, Measure::Curvature, gap, &mut budget, &stop)
            .unwrap();
        let hi = curve
            .greatest(*interval, Measure::Curvature, gap, &mut budget, &stop)
            .unwrap();
        assert!(
            lo.value - gap > 0.49 && hi.value + gap < 1. / 1.98,
            "{lo:?} .. {hi:?}"
        );
        corners += 1;
    }
    assert_eq!((sides, corners), (4, 4));
}

// A separate pocket with four tangent lines and four rational quadratic
// corners. Keep even the exact quarter circle in rational form.
fn control(w: f64) -> Brep {
    let mut profile = Vec::new();
    for (x, y) in [(1., 0.), (0., 1.), (-1., 0.), (0., -1.)] {
        let p = |a, b| p2(x * a - y * b, y * a + x * b);
        profile.push(Segment::line(p(24., -22.), p(24., 22.)));
        profile.push(Segment::rational(p(24., 22.), p(24., 24.), p(22., 24.), w).unwrap());
    }
    cut(&block([-30., -30., 0.], [60., 60., 24.]), profile, vec![])
}

#[test]
fn the_rational_circle_still_has_room_at_1_98() {
    let pocket = control(core::f64::consts::FRAC_1_SQRT_2);
    sweep(&pocket, &[1.5, 1.96, 1.98]);
}

#[test]
fn the_flatter_middle_changes_the_limit_at_the_ends() {
    use scx_blend::{InsertError, PlanError, TraceError};

    let w = 0.70;
    let pocket = control(w);
    // The fit named for the collapsed offset is 0.01 mm below the limit.
    // It must itself build and make both contacts.
    let fit = 1.95;
    sweep(&pocket, &[1.5, fit]);
    let edges = chain(&pocket, &[edge_at(&pocket, [0., -24., 14.])]);
    assert_eq!(edges.len(), 8);
    // Check the cut itself, independently of how the blend reports a limit.
    // At 1.96 the offset speed vanishes at the ends. At 1.98 it changes
    // sign between each end and the middle.
    let limit = 4. * w * w;
    let mut corners = Vec::new();
    for &id in &edges {
        let EdgeShape::Curve { curve, interval } = pocket.edge(id).unwrap().shape() else {
            panic!("collapsed edge")
        };
        if matches!(curve, Curve::Nurbs(_)) {
            let start = radius(curve, interval.min(), Approach::Above);
            let end = radius(curve, interval.max(), Approach::Below);
            let mid = radius(curve, interval.mid(), Approach::Above);
            assert!((start - limit).abs() < 1e-10 && (end - limit).abs() < 1e-10);
            assert!((mid - 2f64.sqrt() / w).abs() < 1e-10);
            assert!(start < 1.98 && end < 1.98 && mid > 1.98);
            corners.push(id);
        }
    }
    assert_eq!(corners.len(), 4);
    let floor = flat(&pocket, 14.).id();
    for r in [1.96, 1.98] {
        let (edge, face, fits) = match blend_sampled(&pocket, &[round_ask(edges.clone(), r)]) {
            Ok(b) => {
                checked_volume(&b, &format!("limit R{r}"));
                contacts(&pocket, &edges, &b, r);
                continue;
            }
            // A partial collapse can be read at the end itself or, beyond
            // the limit, by the ball scan inside the edge. A stalled trace
            // or an empty rail is neither diagnosis.
            Err(InsertError::Plan(PlanError::Trace {
                ask: 0,
                cause: TraceError::OffsetCollapses { edge, face, fits },
            })) => (edge, face, fits),
            Err(InsertError::Plan(PlanError::Trace {
                ask: 0,
                cause:
                    TraceError::TooTight {
                        edge,
                        face,
                        offset,
                        fits,
                        below: Some(bound),
                        ..
                    },
            })) if r > 1.96 => {
                assert!((offset - r).abs() < 1e-10 && (bound - limit).abs() < 1e-10);
                (edge, face, fits)
            }
            Err(e) => panic!("R{r}: {e:?}"),
        };
        assert!(corners.contains(&edge));
        assert_ne!(face, floor);
        assert!(pocket.edge(edge).unwrap().fins().any(|f| f.face == face));
        assert!((fits - fit).abs() < 1e-10, "R{r}: {fits}");
    }
}

fn radius(curve: &Curve, t: f64, side: Approach) -> f64 {
    let [v, a] = curve.jet::<2>(t, side).d;
    let speed = v.length();
    speed * speed * speed / v.cross(a).length()
}

// #506, comment 8116078877. With u = t(1-t) and D the weight polynomial,
// differentiating the rational quadratic gives rho = 4 q^(3/2) / w.
// q increases strictly with u for w < 1/sqrt(2), so there can be only
// one crossing on each half. The endpoints have rho = 4 w².
fn rho(w: f64, t: f64) -> f64 {
    let u = t * (1. - t);
    let d = 1. - 2. * (1. - w) * u;
    let q = w * w + 2. * (1. - 2. * w * w) * u * (w + (1. - w) * (1. - w) * u) / (d * d);
    4. * q * q.sqrt() / w
}

#[test]
fn the_two_offset_singularities_survive_reversal_and_knot_insertion() {
    use core::f64::consts::FRAC_1_SQRT_2;
    use scx_curve::Property;
    use scx_nurbs::KnotVector;

    for w in [FRAC_1_SQRT_2, 0.70] {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            vec![[2., 0., 0.], [2., 2., 0.], [0., 2., 0.]],
            Some(vec![1., w, 1.]),
        )
        .unwrap();
        let split = c.insert_knot(0.5, 1).unwrap();
        for n in [c.reversed(), c, split.reversed(), split] {
            let domain = n.domain();
            // Reversal negates the parameter, including the knot at 1/2.
            let reversed = domain.min() < 0.;
            let curve = Curve::from(n);
            for t in [0., 0.25, 0.5, 0.75, 1.] {
                let at = if reversed { -t } else { t };
                let s = 1. - t;
                let d = 1. - 2. * (1. - w) * t * s;
                let p = Point3::new(2. - 2. * t * t / d, 2. - 2. * s * s / d, 0.);
                assert!((curve.point(at) - p).length() < 1e-14);
                assert!((radius(&curve, at, Approach::Above) - rho(w, t)).abs() < 1e-12);
            }
            for r in [1.5, 1.96, 1.98] {
                let zeros = curve
                    .property_zeros(
                        domain,
                        Property::Radius(r),
                        1e-10,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                if w == FRAC_1_SQRT_2 || r < 1.96 {
                    assert!(zeros.is_empty(), "w={w} R{r}: {zeros:?}");
                    continue;
                }
                let [left, right] = zeros.as_slice() else {
                    panic!("w={w} R{r}: {zeros:?}")
                };
                assert!(left.end() < domain.mid() && right.start() > domain.mid());
                let (a, b) = if reversed {
                    (-right.end(), -left.start())
                } else {
                    (left.start(), right.end())
                };
                for t in [a, b] {
                    assert!((rho(w, t) - r).abs() < 1e-9, "R{r}: {zeros:?}");
                }
                if r > 1.96 {
                    assert!(a > 0. && b < 1.);
                } else {
                    assert!(a < 1e-8 && b > 1. - 1e-8);
                }
            }
        }
    }
}
