// Written for solidcorex. Apache-2.0.
//! Row PF7425: a sampled net that no halving brings within its tolerance is kept, and its rails
//! say so. A round's foot jumps along a wall's line where the wall turns. One jump past the
//! tolerance splits the round; several, each under it and all within a span, do not, and the
//! halvings stop before they part them. Lines far enough apart are parted, and the net is within
//! its tolerance (row PF6126).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, Marks, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The lines the front wall turns at.
const LINES: u32 = 4;
const R: f64 = 2.0;

/// The front wall's lean `g(x)` at its ends and at its lines, `apart` from each other, a polyline that rises from 0 at `x = -20`
/// to about `lean` at the middle and falls back, its slope less by one step at each line.
fn leans(lean: f64, apart: f64) -> Vec<(f64, f64)> {
    let mut at = vec![(-20.0, 0.0)];
    let mut slope = lean / 20.0;
    for j in 0..LINES {
        let x = (f64::from(j) - 0.5 * f64::from(LINES - 1)) * apart;
        let &(x0, y0) = at.last().unwrap();
        at.push((x, y0 + slope * (x - x0)));
        slope -= lean / (10.0 * f64::from(LINES));
    }
    at.push((20.0, 0.0));
    at
}

/// A block 40 by 20 by 10 (`|x| <= 20`, `0 <= y <= 20`, `0 <= z <= 10`) whose front wall is one
/// face `y = z g(x)` ([`leans`]): it stands on a straight bottom edge and turns at each line, by
/// more the higher.
fn bent(lean: f64, apart: f64) -> Brep {
    let doc = Document::default();
    let res = doc.resolution();
    let p = Point2::new;
    let c = [p(-20.0, 0.0), p(20.0, 0.0), p(20.0, 20.0), p(-20.0, 20.0)];
    let sides = (0..4)
        .map(|i| Segment::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    let block = in_mode(Proofs::Prove, |cx| {
        extrude_joined(
            &Region::new(sides, vec![], res).unwrap(),
            &[vec![false; 4]],
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let on_front = |q: Point3| q.y.abs() < 1e-9;
    let front = block
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = block.edge(u.record().edge).unwrap();
                on_front(e.start().point()) && on_front(e.end().point())
            })
        })
        .unwrap()
        .id();
    let top = block
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| on_front(v.point()) && v.point().z > 9.0)
        })
        .unwrap();
    let from = top.start().point().x;
    let at = leans(lean, apart);
    let ku = || {
        let mut k = vec![-20.0];
        k.extend(at.iter().map(|p| p.0));
        k.push(20.0);
        KnotVector::new(1, k).unwrap()
    };
    let kv = KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap();
    // the net's normal on the side of the plane's it stands for
    let Surface::Plane(was) = block.face(front).unwrap().surface() else {
        panic!("a plane");
    };
    let way = -was.frame().z().as_vec().y;
    let net: Vec<_> = at
        .iter()
        .flat_map(|&(x, y)| [[x * way, 0.0, 0.0], [x * way, 10.0 * y, 10.0]])
        .collect();
    let wall = NurbsSurface::new(ku(), kv, Net::new(at.len(), 2, net).unwrap(), None).unwrap();
    let rim = NurbsCurve::new(
        ku(),
        at.iter()
            .map(|&(x, y)| [-from.signum() * x, 10.0 * y, 10.0])
            .collect(),
        None,
    )
    .unwrap();
    let top = top.id();
    let mut draft = block.edit();
    draft.face_mut(front).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    draft.edge_mut(top).unwrap().shape = EdgeShape::Curve {
        interval: rim.domain(),
        curve: Curve::Nurbs(Arc::new(rim)),
    };
    for f in block.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The bottom edge of the front wall.
fn front_edge(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let q = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                q.z.abs() < 1e-9 && q.y.abs() < 1e-9
            })
        })
        .map(Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The distance from `c` to the wall `y = z g(x)`: on each piece between two lines the nearest
/// point by turns along `x` and `z`, in each of which the wall is straight. The wall is within
/// 1e-4 of the plane `y = 0`, so each turn gains 1e-8.
fn to_wall(at: &[(f64, f64)], c: [f64; 3]) -> f64 {
    let nearest = |w: &[(f64, f64)]| {
        let ((x0, g0), (x1, g1)) = (w[0], w[1]);
        let m = (g1 - g0) / (x1 - x0);
        let g = |x: f64| g0 + m * (x - x0);
        let (mut x, mut z) = (c[0].clamp(x0, x1), c[2]);
        for _ in 0..8 {
            // the least of `(y0 + k s - c_y)^2 + (s - c_s)^2` over `s`
            let k = m * z;
            x = ((c[0] + k * (c[1] - z * (g0 - m * x0))) / (1.0 + k * k)).clamp(x0, x1);
            z = (c[2] + g(x) * c[1]) / (1.0 + g(x) * g(x));
        }
        fmath::hypot(fmath::hypot(x - c[0], z - c[2]), z * g(x) - c[1])
    };
    at.windows(2).map(nearest).fold(f64::INFINITY, f64::min)
}

/// The `y` of the centre of the ball that stands on the floor at `x` and touches the wall.
fn centre(at: &[(f64, f64)], x: f64) -> f64 {
    let mut y = R;
    for _ in 0..4 {
        // the wall leans by at most 4e-5, so the distance grows with `y` at the rate 1 to 1e-9
        y += R - to_wall(at, [x, y, R]);
    }
    y
}

/// The most `off` says of the fractions `s` of a run: 4001 over it, and as many over its middle
/// hundredth, where the wall's lines are; none a halving of the run.
fn close(off: impl Fn(f64) -> f64) -> f64 {
    (0..4001)
        .flat_map(|i| [1.0, 0.01].map(|over| 0.5 + over * ((f64::from(i) + 0.37) / 4001.0 - 0.5)))
        .map(off)
        .fold(0.0, f64::max)
}

/// Whether a record of `e`, its own or a use's, says its net is over its tolerance.
fn says_over(e: Edge<'_>) -> bool {
    e.accuracy()
        .into_iter()
        .chain(e.uses().filter_map(scx_brep::Use::bound))
        .any(|r| {
            r.basis
                .debts()
                .sampled()
                .any(|o| o == Owed::NetOverTolerance)
        })
}

/// The rails of `b` whose net is over its tolerance, by their middle's height: the decision site
/// each names, and the largest distance its records state.
fn over_rails(b: &Brep) -> Vec<(Option<Owed>, f64)> {
    let mut rails: Vec<_> = b
        .edges()
        .filter(|&e| says_over(e))
        .map(|e| {
            let most = e
                .accuracy()
                .into_iter()
                .chain(e.uses().filter_map(scx_brep::Use::bound))
                .map(|r| r.acc.length().mm())
                .fold(0.0, f64::max);
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a rail is a curve");
            };
            (
                curve.point(interval.mid()).z,
                Marks::of_edge(e).0.decided().next(),
                most,
            )
        })
        .collect();
    rails.sort_by(|a, b| a.0.total_cmp(&b.0));
    rails.into_iter().map(|(_, d, g)| (d, g)).collect()
}

/// `b` turned about the vertical and moved.
fn moved(b: &Brep, doc: Document) -> Brep {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let turn = Affine::rotation(Point3::new(3.0, -2.0, 0.0), up, 0.3).unwrap();
    let mut d = b.edit();
    d.transform(&turn, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// The march of a round on a NURBS wall is decided by samples, at a site the rails name, and its
/// net is over its tolerance besides: a rail says both, neither in the other's place, and still
/// does when the body is moved and when it is written and read back. The site is the one the
/// same round names on a wall that hardly turns, whose net is within its tolerance.
#[test]
fn a_rail_names_its_decision_and_its_nets_overrun_through_a_move_and_a_record() {
    let within = rounded(&bent(4e-7, 1e-4));
    assert!(over_rails(&within).is_empty());
    let sites: Vec<Owed> = within
        .edges()
        .filter_map(|e| Marks::of_edge(e).0.decided().next())
        .collect();
    let round = rounded(&bent(-4e-5, 1e-6));
    let rails = over_rails(&round);
    assert_eq!(rails.len(), 2, "{rails:?}");
    for (site, gap) in &rails {
        let site = site.expect("the march's decision");
        assert!(site.site().is_some(), "{site:?} is no decision site");
        assert!(sites.contains(&site), "{site:?}, not one of {sites:?}");
        assert!(5e-6 < *gap && *gap < 5e-5, "{gap}");
    }

    let doc = Document::default();
    let text = scx_record::write_text(&round).unwrap();
    let read = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
    assert_eq!(over_rails(&read), rails);

    let there = over_rails(&moved(&round, doc));
    assert_eq!(there.len(), 2, "{there:?}");
    for ((site, gap), (was, had)) in there.iter().zip(&rails) {
        assert_eq!(site, was);
        // to the rounding of the moved coordinates
        assert!((gap - had).abs() < 1e-12, "{gap}, {had} before");
    }
}

/// The front edge of `body` rounded, sampled.
fn rounded(body: &Brep) -> Brep {
    let edges = front_edge(body);
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    in_mode(Proofs::Sample, |cx| blend(body, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// The round of a wall with lines `apart` and lean `lean` is one face and does not pass what it
/// says of itself: the rail on the floor lies in it and the rail on the wall is off it by no more
/// than the use there states; each end of a rail is off the block's end or its wall by no more
/// than its vertex states; the face stands off the ball's true envelope by no more than the net's
/// own gap. The volume is the closed form: a corner of angle `pi / 2 - g` loses
/// `r^2 (cot(a / 2) - (pi - a) / 2) = r^2 (1 - pi / 4 + g / 2)` of its section, to `g^2`. Returns
/// the net's gap and the distances the two rails' supports state.
fn holds_what_it_says(lean: f64, apart: f64) -> (f64, Vec<(bool, f64)>) {
    let (body, at) = (bent(lean, apart), leans(lean, apart));
    let round = rounded(&body);
    let faces: Vec<_> = round
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .collect();
    let [face] = faces.as_slice() else {
        panic!("lean {lean}, {apart} apart: {} round faces", faces.len());
    };
    let Surface::Procedural(p) = face.surface() else {
        unreachable!()
    };
    let Definition::Blend(b) = p.definition() else {
        panic!("a round");
    };
    let gap = b.base().sampled().unwrap();
    let mut stated = Vec::new();
    for u in face.uses() {
        let e = round.edge(u.record().edge).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a rail is a curve");
        };
        // an arc in an end wall
        if curve.point(interval.mid()).x.abs() > 19.0 {
            continue;
        }
        let on_floor = curve.point(interval.mid()).z.abs() < 1.0;
        let off = |q: Point3| {
            if on_floor {
                q.z.abs()
            } else {
                to_wall(&at, [q.x, q.y, q.z])
            }
        };
        let states = round
            .faces()
            .filter(|f| f.id() != face.id())
            .flat_map(scx_brep::Face::uses)
            .filter(|w| w.record().edge == e.id())
            .filter_map(scx_brep::Use::bound)
            .map(|r| r.acc.length().mm())
            .fold(0.0, f64::max);
        let most = close(|s| off(curve.point(interval.min() + interval.length() * s)));
        // a coordinate of 20 is rounded by 4e-15
        assert!(
            most <= states + 1e-14,
            "lean {lean}, {apart} apart: {most} found, {states} stated"
        );
        for v in [e.start(), e.end()] {
            let q = v.point();
            let found = off(q).max((q.x.abs() - 20.0).abs());
            let states = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
            assert!(
                found <= states + 1e-14,
                "lean {lean}, {apart} apart: an end {found} off, {states} stated"
            );
        }
        stated.push((says_over(e), states));
    }
    assert_eq!(stated.len(), 2, "lean {lean}, {apart} apart: {stated:?}");
    let (surface, uv) = (face.surface(), face.uv_box().unwrap());
    let (u, v) = (uv.x_interval(), uv.y_interval());
    for j in 0..=8 {
        let v = v.min() + v.length() * f64::from(j) / 8.0;
        let most = close(|s| {
            let q = surface.point(Point2::new(u.min() + u.length() * s, v));
            // the centre's line runs along x to 4e-6, so its nearest point is at `q`'s x
            (fmath::hypot(q.y - centre(&at, q.x), q.z - R) - R).abs()
        });
        assert!(
            most <= gap,
            "lean {lean}, {apart} apart: {most} off the ball, {gap} stated"
        );
    }
    // `g`'s mean over the edge, by the trapezium on each piece
    let mean = at
        .windows(2)
        .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
        .sum::<f64>()
        / 40.0;
    let want = 40.0 * R * R * (1.0 - FRAC_PI_4 + 0.5 * mean);
    let got = vol(&body) - vol(&round);
    // the round's face, a quarter turn of radius 2 and 40 long, off by at most the gap
    let reach = gap * 40.0 * R * FRAC_PI_2;
    assert!(
        (got - want).abs() <= reach,
        "lean {lean}, {apart} apart: {got}, not {want}"
    );
    (gap, stated)
}

/// The wall turns inward at four lines 1e-5 or 1e-6 apart, by 2e-6 each at the foot's height: the
/// foot jumps 4e-6 at each, under the tolerance 5e-6, and 1.6e-5 over the four, which no halving
/// parts. The two rails owe `NetOverTolerance`, and the wall's states no less than the net's gap.
#[test]
fn a_round_over_a_wall_turning_at_close_lines_states_its_gap() {
    for apart in [1e-5, 1e-6] {
        let (gap, stated) = holds_what_it_says(-4e-5, apart);
        assert!(5e-6 < gap && gap < 5e-5, "{apart} apart: {gap}");
        assert!(stated.iter().all(|s| s.0), "{apart} apart: {stated:?}");
        let most = stated.iter().map(|s| s.1).fold(0.0, f64::max);
        assert!(gap <= most, "{apart} apart: {gap}, {stated:?}");
    }
}

/// The same wall where the halvings part the lines, one foot's jump of 4e-6 to a span at most:
/// the net is within the tolerance (1.7e-6 by its own measure) and no rail says otherwise. The
/// ball rests on each line of a wall that turns away from it for 4e-6 of its way, where there is
/// no foot on either side: a step that ended there went on from a false one, and at 3e-5 apart
/// the round was refused.
#[test]
fn a_round_over_lines_its_halvings_part_is_within_the_tolerance() {
    for (lean, apart) in [
        (4e-5, 1e-4),
        (-4e-5, 1e-4),
        (4e-5, 3e-5),
        (-4e-5, 3e-5),
        (4e-5, 1e-5),
    ] {
        let (gap, stated) = holds_what_it_says(lean, apart);
        assert!(gap <= 5e-6, "lean {lean}, {apart} apart: {gap}");
        assert!(
            !stated.iter().any(|s| s.0),
            "lean {lean}, {apart} apart: {stated:?}"
        );
    }
}
