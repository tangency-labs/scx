// Written for solidcorex. Apache-2.0.
//! Issue 610. A cylinder stored as a spline and a pair of quartic walls
//! whose contact points and added volume are known independently.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_blend::{BetweenError, MadeBlend, blend_between};
use scx_bodyq::{nurbs_twin, nurbs_twin_of};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::between_faces::{ask, refused, run, tangent_to_both, walls};
use crate::between_lids::{post, stood};
use crate::sc::b3::{close, extrude_on, full_clean, mm, p2, p3, plane_xy, shells, vol};

#[test]
fn the_same_added_volume_through_the_seam() {
    let foot = fmath::atan2(15.0, 20.0);
    for (left, right) in [
        (0.0, PI),
        (foot, PI - foot),
        (-foot, PI + foot),
        (0.3, 1.9),
        (PI, 0.0),
    ] {
        let what = format!("seams at {left}, {right}");
        let plain = stood(&[
            post(0.0, 15.0, [0.0, 30.0], left),
            post(40.0, 15.0, [0.0, 30.0], right),
        ]);
        let sides = [
            walls(&plain, [0.0, 0.0], 15.0),
            walls(&plain, [40.0, 0.0], 15.0),
        ];
        let ids = [sides[0][0], sides[1][0]];
        let asks = [ask(sides, 10.0)];
        let straight = run(&plain, &asks).unwrap();
        let added = vol(straight.body()) - vol(&plain);
        close(added, 3_748.963_723, 1e-6, &what);
        let net = nurbs_twin_of(&plain, &ids).unwrap();
        assert_eq!(net.rewritten.len(), 2);
        let out = run(&net.body, &asks).unwrap();
        full_clean(out.body(), &what);
        close(vol(out.body()) - vol(&net.body), added, 1e-6, &what);
        assert_eq!(out.made.len(), 2);
        assert_ne!(out.made[0].face(), out.made[1].face());
        for made in &out.made {
            assert_eq!(made.between(), ids);
            assert_eq!(made.ask(), 0);
            tangent_to_both(out.body(), made, 10.0, &what);
        }
    }
}

#[test]
fn a_twin_with_net_caps_and_plate() {
    let plain = stood(&[
        post(0.0, 15.0, [0.0, 30.0], 0.0),
        post(40.0, 15.0, [0.0, 30.0], PI),
    ]);
    let sides = [
        walls(&plain, [40.0, 0.0], 15.0),
        walls(&plain, [0.0, 0.0], 15.0),
    ];
    let net = nurbs_twin(&plain, &[]).unwrap().body;
    let out = run(&net, &[ask(sides, 10.0)]).unwrap();
    full_clean(out.body(), "whole twin");
    close(
        vol(out.body()) - vol(&net),
        3_748.963_723,
        1e-6,
        "whole twin",
    );
}

/// x = ±g(y) for g = 9/4 + 7 y²/72 + y⁴/5184 over -9..9.
/// The five Bernstein coefficients below use y = 18 u - 9.
/// g(6) = 6 and g'(6) = 4/3. At y = ±6 the outward normals point
/// to (0, ±14), ten millimetres from either wall.
pub(crate) fn profiles() -> (Brep, [FaceId; 2]) {
    let one = |sign: f64| {
        let x = 11.390_625 * sign;
        let mut rim = Segment::bezier(&[
            p2(x, -9.0),
            p2(0.984_375 * sign, -4.5),
            p2(0.890_625 * sign, 0.0),
            p2(0.984_375 * sign, 4.5),
            p2(x, 9.0),
        ])
        .unwrap();
        if sign > 0.0 {
            rim = rim.reversed();
        }
        let a = p2(sign * 28.0, rim.end().y);
        let b = p2(sign * 28.0, rim.start().y);
        extrude_on(
            &plane_xy(),
            vec![
                rim,
                Segment::line(rim.end(), a),
                Segment::line(a, b),
                Segment::line(b, rim.start()),
            ],
            vec![],
            0.0,
            30.0,
        )
    };
    let body = stood(&[one(-1.0), one(1.0)]);
    let face = |sign: f64| {
        body.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Nurbs(_))
                    && f.surface().point(p2(0.5, 15.0)).x * sign > 0.0
            })
            .unwrap()
            .id()
    };
    let ids = [face(-1.0), face(1.0)];
    (body, ids)
}

#[test]
fn both_actual_contacts_between_the_ends_are_inside_the_reported_bounds() {
    let (b, [left, right]) = profiles();
    // Four integrals of g over 0..6 less two circular segments of half-chord 6.
    let added = 30.0 * (4.0 * (13.5 + 7.0 + 0.3) + 96.0 - 200.0 * fmath::asin(0.6));
    for ids in [[left, right], [right, left]] {
        let out = run(&b, &[ask(ids.map(|id| vec![id]), 10.0)]).unwrap();
        let body = out.body();
        full_clean(body, "quartic walls");
        assert_eq!(shells(body), 1);
        close(vol(body) - vol(&b), added, 1e-6, "quartic walls");
        assert_eq!(out.made.len(), 2);
        let mut signs = Vec::new();
        for m in &out.made {
            assert_eq!(m.between(), ids);
            assert_eq!(m.ask(), 0);
            let round = body.face(m.face()).unwrap();
            let Surface::Cylinder(c) = round.surface() else {
                panic!("missing round")
            };
            assert_eq!(c.radius(), mm(10.0));
            let sign = c.frame().origin().y.signum();
            signs.push(sign);
            let MadeBlend::Rolled(def) = m.blend() else {
                panic!("missing definition")
            };
            let bounds = m.contact_bound().unwrap();
            for ((id, support), limit) in ids.into_iter().zip(def.supports()).zip(bounds) {
                let kept = out.done.changes.faces.kept(id);
                assert_eq!(kept.len(), 2);
                assert!(limit <= body.resolution().approx());
                let edge = round
                    .uses()
                    .find(|u| u.edge().fins().any(|f| kept.contains(&f.face)))
                    .unwrap();
                let wall = edge
                    .edge()
                    .uses_on(|f| kept.contains(&f.id()))
                    .next()
                    .unwrap();
                assert_eq!(support.surface(), b.face(id).unwrap().surface());
                let x = if id == left { -6.0 } else { 6.0 };
                for z in [0.0, 3.7, 11.3, 16.9, 27.1, 30.0] {
                    let p = round.surface().point(edge.uv_at(z));
                    let q = wall.face().surface().point(wall.uv_at(z));
                    assert!(p.distance(q) <= limit.mm(), "{p:?} {q:?} {limit:?}");
                    assert!(q.distance(p3(x, sign * 6.0, z)) < 1e-8);
                    let n =
                        |s: &Surface, uv| Vec3::from(s.normal(uv, [Approach::Above; 2]).unwrap());
                    assert!(
                        (n(round.surface(), edge.uv_at(z))
                            + n(support.surface(), support.rail().point(z)))
                        .length()
                            < 1e-8
                    );
                    assert!(def.spine().point(z).distance(p3(0.0, 14.0 * sign, z)) < 1e-8);
                }
            }
        }
        assert!(signs.contains(&1.0) && signs.contains(&-1.0));
    }
}

#[test]
fn a_ball_that_does_not_reach_across_is_too_small() {
    // the walls stand 4.5 apart at y = 0
    let (b, ids) = profiles();
    for r in [1.0, 2.249] {
        for ids in [ids, [ids[1], ids[0]]] {
            let e = refused(&b, &[ask(ids.map(|id| vec![id]), r)]);
            let BetweenError::TooSmall { ask: 0, gap, .. } = e else {
                panic!("{r}: {e:?}")
            };
            assert!((gap.mm() - 4.5).abs() < 1e-9, "{gap:?}");
        }
    }
}

#[test]
fn proof_shares_the_operations_budget_and_stop() {
    let (b, ids) = profiles();
    let asks = [ask(ids.map(|id| vec![id]), 10.0)];
    let within = |stop: &Stop| {
        let settings = Settings::new().with_budget(1);
        let doc = Document::default();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_between(&b, &asks, &mut cx).unwrap_err().kind()
    };
    let stop = Stop::new();
    assert_eq!(within(&stop), ErrorKind::Exhausted);
    stop.set();
    assert_eq!(within(&stop), ErrorKind::Cancelled);
}

/// The ball touches at `(g(y), y)` and stands at `(0, y + g g')` with the radius
/// `g sqrt(1 + g'^2)`: it closes the gap where that height is more than the radius.
#[test]
fn the_same_walls_over_the_sizes_they_take() {
    let (b, ids) = profiles();
    let g = |y: f64| 2.25 + 7.0 * y * y / 72.0 + fmath::powi(y, 4) / 5184.0;
    let slope = |y: f64| 7.0 * y / 36.0 + fmath::powi(y, 3) / 1296.0;
    for y in [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.9] {
        let r = g(y) * fmath::hypot(1.0, slope(y));
        let deep = y + g(y) * slope(y);
        let request = ask(ids.map(|id| vec![id]), r);
        if deep <= r {
            let e = refused(&b, &[request]);
            assert!(matches!(e, BetweenError::RollsThrough { .. }), "{y}: {e:?}");
            continue;
        }
        let out = run(&b, &[request]).unwrap();
        full_clean(out.body(), "a size");
        // over a quarter: under the wall, and the triangle to the centre less the ball's sector
        let under = 2.25 * y + 7.0 * fmath::powi(y, 3) / 216.0 + fmath::powi(y, 5) / 25920.0;
        let angle = fmath::atan2(1.0, slope(y));
        let area = under + 0.5 * g(y) * (deep - y) - 0.5 * r * r * angle;
        close(
            vol(out.body()) - vol(&b),
            120.0 * area,
            1e-6,
            &format!("{y}"),
        );
    }
}

/// The walls of `body` with `more` knots each, the same shapes. With `spoilt` the second one's
/// last leg but one runs straight on, so its profile is not seen to be convex until the end.
fn refined(body: &Brep, ids: [FaceId; 2], more: u32, spoilt: bool) -> Brep {
    let mut draft = body.edit();
    for id in ids {
        let face = body.face(id).unwrap();
        let Surface::Nurbs(net) = face.surface() else {
            panic!("no net")
        };
        let v = [net.domain().y_min(), net.domain().y_max()];
        let mut rim = net.iso(ParamAxis::V, v[0]).unwrap();
        let over = rim.domain();
        for k in 1..=more {
            let t = over.min() + over.length() * f64::from(k) / f64::from(more + 1);
            rim = rim.insert_knot(t, 1).unwrap();
        }
        let mut points = rim.points().to_vec();
        let n = points.len();
        if spoilt && id == ids[1] {
            let [a, b] = [points[n - 3], points[n - 1]];
            points[n - 2] = [0, 1, 2].map(|k| f64::midpoint(a[k], b[k]));
        }
        let [low, high] = v.map(|v| face.surface().point(p2(over.min(), v)).z);
        let both = points
            .iter()
            .flat_map(|p| [low, high].map(|z| [p[0], p[1], z]))
            .collect();
        let wall = NurbsSurface::new(
            rim.knot_vector().clone(),
            net.knot_vector(ParamAxis::V).clone(),
            Net::new(n, 2, both).unwrap(),
            None,
        )
        .unwrap();
        let rims = v.map(|v| wall.iso(ParamAxis::V, v).unwrap());
        for u in face.uses() {
            let edge = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                interval,
            } = edge.shape()
            else {
                continue;
            };
            let z = edge.start().point().z;
            let rim = rims[usize::from((z - high).abs() < 1e-9)].clone();
            draft.edge_mut(edge.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(rim)),
                interval: *interval,
            };
        }
        draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    }
    draft.finish(&Document::default()).unwrap().0
}

/// Every control point the reading of the walls walks over is paid for first, whether the walls
/// are first tried as copies of cylinders or not: a profile whose last turn alone is wrong costs
/// twice as much more for twice as many more points, and half the grant ends in the budget.
#[test]
fn walls_of_many_points_are_paid_for_before_they_are_read() {
    let (body, ids) = profiles();
    let asks = [ask(ids.map(|id| vec![id]), 10.0)];
    for plain in [true, false] {
        let within = |b: &Brep, limit: u64| {
            let settings = Settings::new()
                .with_budget(limit)
                .with_geometry_promotion_disabled(plain);
            let doc = Document::default();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_between(b, &asks, &mut cx)
        };
        let costs = [64, 128, 256].map(|n| {
            let b = refined(&body, ids, n, true);
            // the least grant under which the refusal is the wall's own
            let (mut under, mut over) = (0, 1 << 24);
            while over - under > 1 {
                let mid = u64::midpoint(under, over);
                match within(&b, mid).unwrap_err() {
                    BetweenError::Wall { .. } => over = mid,
                    BetweenError::Exhausted(_) => under = mid,
                    e => panic!("{e:?}"),
                }
            }
            over
        });
        // two walls, each point at least once for its axis, its rims, the width and the turns
        let [a, b, c] = costs;
        assert!(b - a >= 8 * 64, "{plain}: {costs:?}");
        assert!(c - b >= 8 * 128, "{plain}: {costs:?}");
        assert!(c - b <= 2 * (b - a) + (b - a) / 4, "{plain}: {costs:?}");
        let b = refined(&body, ids, 64, false);
        let out = within(&b, 1 << 24).unwrap();
        full_clean(out.body(), "many points");
        let added = 30.0 * (4.0 * (13.5 + 7.0 + 0.3) + 96.0 - 200.0 * fmath::asin(0.6));
        close(vol(out.body()) - vol(&b), added, 1e-6, "many points");
    }
}

/// `x = -y^2` and `x = 2 + y^2` over `-3..3`, extruded: 2 apart at `y = 0`, where both turn.
/// The offsets touch at the radius 1; from there on the centres stand apart, but the balls leave
/// nothing between them until they stand more than their diameter apart. A ball of
/// `(1 + y^2) sqrt(1 + 4 y^2)` touches at `y` and stands at `y + 2 y (1 + y^2)`.
#[test]
fn two_parabolas_close_their_gap_only_past_the_common_normal() {
    let one = |sign: f64| {
        // y^2 over -3..3 has the coefficients 9, 0, -3, 0, 9
        let at = |c: f64, y: f64| p2(1.0 + sign * (1.0 + c), y);
        let mut rim = Segment::bezier(&[
            at(9.0, -3.0),
            at(0.0, -1.5),
            at(-3.0, 0.0),
            at(0.0, 1.5),
            at(9.0, 3.0),
        ])
        .unwrap();
        if sign > 0.0 {
            rim = rim.reversed();
        }
        let back = 1.0 + sign * 25.0;
        let (a, b) = (p2(back, rim.end().y), p2(back, rim.start().y));
        extrude_on(
            &plane_xy(),
            vec![
                rim,
                Segment::line(rim.end(), a),
                Segment::line(a, b),
                Segment::line(b, rim.start()),
            ],
            vec![],
            0.0,
            30.0,
        )
    };
    let body = stood(&[one(-1.0), one(1.0)]);
    let face = |sign: f64| {
        let on = |f: &scx_brep::Face<'_>| {
            matches!(f.surface(), Surface::Nurbs(_))
                && (f.surface().point(p2(0.5, 0.5)).x - 1.0) * sign > 0.0
        };
        body.faces().find(on).unwrap().id()
    };
    let ids = [face(-1.0), face(1.0)];
    // in one span the control points of the two profiles stand past each other
    let e = refused(&body, &[ask(ids.map(|id| vec![id]), 5.0)]);
    assert!(matches!(e, BetweenError::Wall { .. }), "{e:?}");
    let body = refined(&body, ids, 16, false);
    let touches = |y: f64| {
        let r = (1.0 + y * y) * fmath::hypot(1.0, 2.0 * y);
        (r, y + 2.0 * y * (1.0 + y * y))
    };
    for r in [0.5, 0.999_999] {
        let e = refused(&body, &[ask(ids.map(|id| vec![id]), r)]);
        let BetweenError::TooSmall { gap, .. } = e else {
            panic!("{r}: {e:?}")
        };
        assert!((gap.mm() - 2.0).abs() < 1e-9, "{gap:?}");
    }
    for y in [0.05, 0.3, 0.6, 1.0, 1.5, 2.0] {
        let (r, deep) = touches(y);
        let out = run(&body, &[ask(ids.map(|id| vec![id]), r)]);
        if deep <= r {
            let e = out.unwrap_err();
            assert!(matches!(e, BetweenError::RollsThrough { .. }), "{y}: {e:?}");
            continue;
        }
        let out = out.unwrap();
        full_clean(out.body(), "parabolas");
        let under = y + y * y * y / 3.0;
        let angle = fmath::atan2(1.0, 2.0 * y);
        let area = under + 0.5 * (1.0 + y * y) * (deep - y) - 0.5 * r * r * angle;
        close(
            vol(out.body()) - vol(&body),
            120.0 * area,
            1e-6,
            &format!("parabolas {y}"),
        );
    }
}
