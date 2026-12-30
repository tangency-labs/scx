// Written for solidcorex. Apache-2.0.
//! A round between a wall and a floor that stand between two barrels, so large that its rail on
//! the floor meets the barrels past the end of the rounded edge (row `PF7802`, solidcore #36708).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::fmath;
use scx_num::vector2d::Vec2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::sc::{
    block, cut, cylinder, edge_at, extrude_xy, frame, mm, polygon, round, sound, union, vol,
    with_cx,
};

/// What a concave round `r` between `x = 0` and `z = 40` adds between the cylinders 20 and 25,
/// by Simpson's rule over the angle of the section.
fn between_barrels(r: f64) -> f64 {
    let n = 4000_u32;
    let h = 0.5 * PI / f64::from(n);
    let f = |a: f64| {
        let x = r * (1.0 - fmath::cos(a));
        let w = r * (1.0 - fmath::sin(a));
        let hy = (625.0 - x * x).max(0.0).sqrt() - (400.0 - x * x).max(0.0).sqrt();
        w * hy * r * fmath::sin(a)
    };
    let inner: f64 = (1..n)
        .map(|i| f(f64::from(i) * h) * if i % 2 == 0 { 2.0 } else { 4.0 })
        .sum();
    (f(0.0) + inner + f(0.5 * PI)) * h / 3.0
}

/// A barrel of 25 bored 20 with a web tangent to it, the half `x > 0` cut down to `z = 40`: the
/// cut's wall stands on its floor between the two cylinders at `y` 20 to 25 and -25 to -20.
fn part(seam: f64) -> Brep {
    let axis = [fmath::cos(seam), fmath::sin(seam), 0.0];
    let tube = |r: f64, z: f64, h: f64| {
        let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], axis);
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
    };
    let web = block([-20.0, -25.0, 0.0], [20.0, 50.0, 100.0]);
    let b = cut(
        &union(&tube(25.0, 0.0, 100.0), &web),
        &tube(20.0, -5.0, 110.0),
    );
    cut(&b, &block([0.0, -35.0, 40.0], [35.0, 70.0, 20.0]))
}

/// The parts, sizes and picks (whether the wall's other foot, at `y` -25 to -20, is rounded too).
const CASES: [(f64, f64, bool); 9] = [
    (0.0, 10.0, false),
    (0.0, 14.0, false),
    (0.0, 15.0, false),
    (0.0, 16.0, false),
    (0.0, 18.0, false),
    (0.0, 20.0, false),
    (0.45, 18.0, false),
    (0.45, 20.0, false),
    (0.0, 18.0, true),
];

/// `b`'s wall foot rounded `r`: the added volume is the integral's and the body is sound.
/// `Err` the refusal.
fn holds(b: &Brep, r: f64, both: bool, case: &str) -> Result<(), InsertError> {
    let mut edges = vec![edge_at(b, [0.0, 22.5, 40.0])];
    if both {
        edges.push(edge_at(b, [0.0, -22.5, 40.0]));
    }
    let got = round(b, &edges, r)?;
    let want = edges.len() as f64 * between_barrels(r);
    let added = vol(&got) - vol(b);
    assert!((added - want).abs() < 1e-5, "{case}: {added}, want {want}");
    sound(case, &got);
    Ok(())
}

#[test]
fn a_round_past_its_edge_s_end_stops_on_the_barrels() {
    for (seam, r, both) in CASES {
        let case = format!("seam {seam} r {r} both {both}");
        holds(&part(seam), r, both, &case).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    }
}

/// The same parts written as nets are refused at every size, 10 included, where the rail still
/// runs beside the edge. One that builds must be the right size.
#[test]
fn a_round_past_its_edge_s_end_on_nets_is_refused_or_right() {
    for (seam, r, both) in CASES {
        let twin = scx_bodyq::nurbs_twin(&part(seam), &[]).unwrap().body;
        let case = format!("twin seam {seam} r {r} both {both}");
        if let Err(e) = holds(&twin, r, both, &case) {
            assert!(
                matches!(e, InsertError::Unrolled { .. } | InsertError::Geom { .. }),
                "{case}: {e:?}"
            );
        }
    }
}

/// A wall on a floor, both cut off by the planes `y = x` and `y = x + 10`: the foot runs from
/// `y` 0 to 10, a round's rail on the floor from `r` to `r + 10`.
fn slanted() -> Brep {
    let part = |x0: f64, x1: f64, z0: f64, z1: f64| {
        let outline = polygon(&[[x0, x0], [x1, x1], [x1, x1 + 10.0], [x0, x0 + 10.0]]);
        extrude_xy(outline, vec![], z0, z1)
    };
    union(&part(-5.0, 30.0, 0.0, 5.0), &part(-5.0, 0.0, 0.0, 40.0))
}

/// Every section of the slanted part's round is `(1 - pi / 4) r^2` and 10 long, wherever its
/// rail lies.
#[test]
fn a_round_past_its_edge_s_end_between_slanted_ends_has_the_closed_volume() {
    let b = slanted();
    for r in [4.0, 9.0, 10.0, 14.0, 25.0] {
        let got = round(&b, &[edge_at(&b, [0.0, 5.0, 5.0])], r)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let (added, want) = (vol(&got) - vol(&b), 10.0 * (1.0 - 0.25 * PI) * r * r);
        assert!(
            (added - want).abs() < 1e-7 * want,
            "r {r}: {added}, want {want}"
        );
        sound(&format!("slanted r {r}"), &got);
    }
}

/// A floor 6 wide beside the wall that widens past `y = 12`: a round's rail at `x = 10` runs
/// beside the floor all along the edge and crosses only the wide part, which no side edge of
/// the foot reaches. That part does not hold the round: the ball rests on the floor's near edge, 6
/// from the wall, all along the foot's 10, as on a floor 6 wide throughout (row `PF11898`).
#[test]
fn a_far_part_of_the_floor_does_not_hold_the_round() {
    let floor = polygon(&[
        [-5.0, 0.0],
        [6.0, 0.0],
        [6.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [-5.0, 20.0],
    ]);
    let b = union(
        &extrude_xy(floor, vec![], 0.0, 5.0),
        &block([-5.0, 0.0, 0.0], [5.0, 10.0, 40.0]),
    );
    let got = round(&b, &[edge_at(&b, [0.0, 5.0, 5.0])], 10.0).unwrap();
    // the centre stands 10 off the wall and `h` over the floor, at 10 from its edge: the trapezoid
    // of the foot, the edge, the centre and the ball's foot on the wall, less the ball's sector
    let h = 84.0_f64.sqrt();
    let want = 10.0 * (0.5 * h * 16.0 - 50.0 * fmath::acos(0.4));
    let added = vol(&got) - vol(&b);
    assert!((added - want).abs() < 1e-7 * want, "{added}, want {want}");
    sound("far part", &got);
}

/// A hole of radius 1 through the slanted floor, on the rail of a round of 10 where it is
/// halfway between the floor's ends: the ends are where they were, and the rail is not on the
/// floor from one to the other. Refused, as before the round could be traced past its edge.
#[test]
fn a_hole_on_the_rail_s_way_between_the_ends_is_no_floor() {
    let b = slanted();
    let e = [0.0, 5.0, 5.0];
    for at in [[10.0, 15.0], [10.0, 12.0], [10.0, 18.0]] {
        let hole = cylinder([at[0], at[1], -1.0], [0.0, 0.0, 1.0], 1.0, 10.0);
        let b = cut(&b, &hole);
        let got = round(&b, &[edge_at(&b, e)], 10.0).map(|x| vol(&x) - vol(&b));
        assert!(
            matches!(got, Err(InsertError::Unrolled { .. })),
            "hole at {at:?}: {got:?}"
        );
    }
}

/// `b` with its face `f`, a barrel up to `z = 40`, on a cubic net of the same cylinder that
/// goes on above it: straight up where `bend` is 0, else `bend t^2 (1 - t)` aside in `y`, `t`
/// from 0 at 40 to 1 at `40 + r`.
fn barrel_on_a_net(b: &Brep, f: FaceId, r: f64, bend: f64) -> Brep {
    let twin = scx_bodyq::nurbs_twin_of(b, &[f]).unwrap().body;
    let mut draft = twin.edit();
    let rec = draft.face_mut(f).unwrap();
    let Surface::Nurbs(n) = &rec.surface else {
        panic!("no net")
    };
    let (weights, points) = (n.weights().unwrap(), n.points());
    assert_eq!((n.degree(ParamAxis::V), points.ncols()), (1, 2));
    let v = n.knots(ParamAxis::V);
    let (v0, v1) = (v[1], v[2]);
    let z = |j: usize| points.get(0, j).unwrap()[2];
    assert!(
        (z(1) - 40.0).abs() < 1e-9 && z(0) < 1e-9,
        "{} {}",
        z(0),
        z(1)
    );
    let v2 = v1 + (v1 - v0) * r / 40.0;
    let (mut net, mut ws) = (Vec::new(), Vec::new());
    for i in 0..points.nrows() {
        let [x, y, _] = *points.get(i, 0).unwrap();
        // t^2 (1 - t) is a third of the cubic's third Bernstein polynomial
        for (z, aside) in [
            (0.0, 0.0),
            (40.0 / 3.0, 0.0),
            (80.0 / 3.0, 0.0),
            (40.0, 0.0),
            (40.0 + r / 3.0, 0.0),
            (40.0 + 2.0 * r / 3.0, bend / 3.0),
            (40.0 + r, 0.0),
        ] {
            net.push([x, y + aside, z]);
            ws.push(*weights.get(i, 0).unwrap());
        }
    }
    let knots = vec![v0, v0, v0, v0, v1, v1, v1, v2, v2, v2, v2];
    let u = KnotVector::new(n.degree(ParamAxis::U), n.knots(ParamAxis::U).to_vec()).unwrap();
    let rows = points.nrows();
    let made = NurbsSurface::new(
        u,
        KnotVector::new(3, knots).unwrap(),
        Net::new(rows, 7, net).unwrap(),
        Some(Net::new(rows, 7, ws).unwrap()),
    )
    .unwrap();
    rec.surface = Surface::Nurbs(std::sync::Arc::new(made));
    draft
        .finish(&Document::with_resolution(b.resolution()))
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The web and the barrel are one end only as a plane and a cylinder that share the line
/// between them however far it runs on. On a net the barrel agrees with the web at the foot's
/// end just the same, and may part from it above, where the body does not show it: 0.0148 aside
/// here, and back on the line at the round's own height. Neither net is read as one with the
/// web.
#[test]
fn a_barrel_that_may_part_from_the_web_above_the_foot_is_no_one_end() {
    let b = part(0.0);
    let r = 18.0;
    let barrel = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 25.0).abs() < 1e-9)
                && f.uses().all(|u| {
                    let e = b.edge(u.record().edge).unwrap();
                    [e.start(), e.end()]
                        .iter()
                        .all(|v| v.point().z <= 40.0 + 1e-9)
                })
        })
        .unwrap()
        .id();
    for bend in [0.0, 0.1] {
        let net = barrel_on_a_net(&b, barrel, r, bend);
        sound(&format!("net bend {bend}"), &net);
        let got = round(&net, &[edge_at(&net, [0.0, -22.5, 40.0])], r).map(|x| vol(&x) - vol(&net));
        assert!(
            matches!(
                got,
                Err(InsertError::Unrolled { .. } | InsertError::Geom { .. })
            ),
            "bend {bend}: {got:?}"
        );
    }
}

/// `b` with the image on the web of the straight edge at `x = 0`, `y = -25`, up to `z = 40`, a
/// quadratic: the straight line it was over the edge, and `4 bend t (1 - t)` aside of it in the
/// web's plane on the way on to `40 + r`, `t` from 0 to 1.
fn web_image_bent(b: &Brep, r: f64, bend: f64) -> Brep {
    let seam = b
        .edges()
        .find(|e| {
            let ends = [e.start().point(), e.end().point()];
            ends.iter()
                .all(|p| p.x.abs() < 1e-9 && (p.y + 25.0).abs() < 1e-9)
                && ends.iter().any(|p| p.z.abs() < 1e-9)
                && ends.iter().any(|p| (p.z - 40.0).abs() < 1e-9)
        })
        .unwrap();
    let EdgeShape::Curve { interval, .. } = seam.shape() else {
        panic!("no curve")
    };
    let web = seam
        .uses()
        .find(|u| matches!(u.face().surface(), Surface::Plane(_)))
        .unwrap();
    let UseGeom::Pcurve {
        curve: Curve2::Line(line),
        ..
    } = web.geom()
    else {
        panic!("no line")
    };
    let up = seam.end().point().z > seam.start().point().z;
    let (t0, t1) = (interval.min(), interval.max());
    let reach = (t1 - t0) * r / 40.0;
    let along = line.direction();
    let aside = Vec2::new(-along.y, along.x) * (2.0 * bend / along.length());
    let on = |t: f64| line.point(t);
    // the bend's Bernstein polynomials: only the middle one, twice its height
    let (knots, points) = if up {
        let t2 = t1 + reach;
        (
            vec![t0, t0, t0, t1, t1, t2, t2, t2],
            [
                on(t0),
                on(0.5 * (t0 + t1)),
                on(t1),
                on(0.5 * (t1 + t2)) + aside,
                on(t2),
            ],
        )
    } else {
        let t2 = t0 - reach;
        (
            vec![t2, t2, t2, t0, t0, t1, t1, t1],
            [
                on(t2),
                on(0.5 * (t2 + t0)) + aside,
                on(t0),
                on(0.5 * (t0 + t1)),
                on(t1),
            ],
        )
    };
    let bent = NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        points.iter().map(|p| [p.x, p.y]).collect(),
        None,
    )
    .unwrap();
    let (id, face) = (seam.id(), web.face().id());
    let mut draft = b.edit();
    draft
        .edit_face(face, |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if u.edge == id
                    && let UseGeom::Pcurve { curve, .. } = &mut u.geom
                {
                    *curve = Curve2::Nurbs(std::sync::Arc::new(bent.clone()));
                }
            }
        })
        .unwrap();
    draft
        .finish(&Document::with_resolution(b.resolution()))
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The barrel and the web as they are, the image on the web of the edge between them 0.025
/// aside past the edge's end, or a spline of the same straight line there: the edge is not
/// carried on over an image not known to follow it. As stored (`None`), the round is built.
#[test]
fn an_edge_whose_image_leaves_it_past_its_end_is_not_carried_on() {
    let (b, r) = (part(0.0), 18.0);
    let at = [0.0, -22.5, 40.0];
    for bend in [None, Some(0.0), Some(0.025)] {
        let body = bend.map_or_else(|| b.clone(), |bend| web_image_bent(&b, r, bend));
        sound(&format!("image bent {bend:?}"), &body);
        let got = round(&body, &[edge_at(&body, at)], r).map(|x| vol(&x) - vol(&body));
        match (bend, &got) {
            (None, Ok(added)) => assert!((added - between_barrels(r)).abs() < 1e-5, "{added}"),
            (Some(_), Err(InsertError::Unrolled { .. })) => {}
            _ => panic!("bend {bend:?}: {got:?}"),
        }
    }
}
