// Written for solidcorex. Apache-2.0.
//! The Setback's geometry against closed forms (row `BL14a`'s truth). On the block corner at
//! `(10, 10, 10)` each round's rail lies `r` into each face, so with radii 1, 2 and 3 along
//! x, y and z the setbacks are 3.25, 3.5 and 4.5 (`max(1.5 r, least + r/4)`), each section
//! is the circle of radius `r` about the point `r` in from both its faces at its setback, and
//! the spring on a face from round `i` to round `j` is the parabola on the rail ends `P`,
//! `Q` and the rails' crossing `X`, its base point `(P + 2X + Q) / 4`. The scale search
//! claims the least scale only for a predicate proved monotone.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, Corner, HoleError, Monotone, ScaleClaim, ScaleFound,
    ScaleGrid, ScaleProof, ScaleWhy, SectionForm, SetBack, SetbackError, SetbackHole, Size,
    SpringForm, open_scale, plan, search_scale, setback_hole,
};
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Rho, Section};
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

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn planned(body: &Brep, asks: &[BlendAsk]) -> scx_blend::Plan {
    let doc = Document::default();
    plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn near(a: Point3, b: Point3) {
    assert!((a - b).length() <= 1e-9, "{a:?} != {b:?}");
}

fn corner_of(plan: &scx_blend::Plan, n: usize) -> &Corner {
    plan.corners()
        .iter()
        .find(|c| c.blended().len() == n)
        .unwrap()
}

/// The hole of rounds 1, 2, 3 along x, y, z at the block corner, under `opts`.
fn unequal(opts: &BlendOptions) -> (Brep, [EdgeId; 3], Result<SetbackHole, HoleError>) {
    let body = block();
    let edges = corner_edges(&body);
    let [x, y, z] = edges;
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let plan = planned(&body, &asks);
    let hole = setback_hole(&body, &plan, &asks, corner_of(&plan, 3), opts);
    (body, edges, hole)
}

#[test]
fn a_block_corner_s_sections_sit_at_their_setbacks_about_their_balls() {
    let (_, [x, y, z], hole) = unequal(&BlendOptions::default());
    let hole = hole.unwrap();
    assert_eq!(hole.sections.len(), 3);
    // (edge, radius, setback, centre, rail ends on its faces)
    let want = [
        (
            x,
            1.0,
            3.25,
            p(6.75, 9.0, 9.0),
            [p(6.75, 9.0, 10.0), p(6.75, 10.0, 9.0)],
        ),
        (
            y,
            2.0,
            3.5,
            p(8.0, 6.5, 8.0),
            [p(8.0, 6.5, 10.0), p(10.0, 6.5, 8.0)],
        ),
        (
            z,
            3.0,
            4.5,
            p(7.0, 7.0, 5.5),
            [p(7.0, 10.0, 5.5), p(10.0, 7.0, 5.5)],
        ),
    ];
    for (e, r, d, centre, ends) in want {
        let s = hole.sections.iter().find(|s| s.edge == e).unwrap();
        let set = hole.setbacks.iter().find(|s| s.edge == e).unwrap();
        assert!((set.chosen.mm() - d).abs() <= 1e-12);
        let SectionForm::Arc { centre: c0, radius } = s.form else {
            panic!("{:?}", s.form)
        };
        assert!((radius.mm() - r).abs() <= 1e-12);
        near(c0, centre);
        for q in ends {
            assert!(s.ends.iter().any(|x| (*x - q).length() <= 1e-9), "{q:?}");
        }
        let Curve::Circle(_) = &s.curve else {
            panic!("{:?}", s.curve)
        };
        let c = &s.curve;
        near(c.point(s.over.min()), s.ends[0]);
        near(c.point(s.over.max()), s.ends[1]);
        // a quarter turn, the short arc, whose middle faces the edge
        assert!((s.over.length() - core::f64::consts::FRAC_PI_2).abs() <= 1e-12);
        let mid = c.point(s.over.mid());
        assert!(((mid - centre).length() - r).abs() <= 1e-9);
        let to_corner = p(10.0, 10.0, 10.0) - centre;
        assert!((mid - centre).dot(to_corner) > 0.0);
    }
}

#[test]
fn a_block_corner_s_springs_are_parabolas_tangent_to_the_rails() {
    let (_, [x, y, z], hole) = unequal(&BlendOptions::default());
    let hole = hole.unwrap();
    // (from, to, P, X, Q, base (P + 2X + Q) / 4, the face's fixed coordinate)
    let want = [
        (
            x,
            y,
            p(6.75, 9.0, 10.0),
            p(8.0, 9.0, 10.0),
            p(8.0, 6.5, 10.0),
        ),
        (
            x,
            z,
            p(6.75, 10.0, 9.0),
            p(7.0, 10.0, 9.0),
            p(7.0, 10.0, 5.5),
        ),
        (
            y,
            z,
            p(10.0, 6.5, 8.0),
            p(10.0, 7.0, 8.0),
            p(10.0, 7.0, 5.5),
        ),
    ];
    let dir = |e: EdgeId| {
        if e == x {
            Vec3::new(-1.0, 0.0, 0.0)
        } else if e == y {
            Vec3::new(0.0, -1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, -1.0)
        }
    };
    assert_eq!(hole.springs.len(), 3);
    for (a, b, pp, xx, qq) in want {
        let s = hole
            .springs
            .iter()
            .find(|s| (s.from == a && s.to == b) || (s.from == b && s.to == a))
            .unwrap();
        let (pp, qq) = if s.from == a { (pp, qq) } else { (qq, pp) };
        near(s.ends[0], pp);
        near(s.ends[1], qq);
        let SpringForm::Parabola { crossing } = s.form else {
            panic!("{:?}", s.form);
        };
        near(crossing, xx);
        let base = p(
            (pp.x + 2.0 * xx.x + qq.x) / 4.0,
            (pp.y + 2.0 * xx.y + qq.y) / 4.0,
            (pp.z + 2.0 * xx.z + qq.z) / 4.0,
        );
        near(s.base, base);
        let Curve::Parabola(_) = &s.curve else {
            panic!("{:?}", s.curve)
        };
        let at = |t: f64| s.curve.point(t);
        near(at(s.over.min()), pp);
        near(at(s.over.max()), qq);
        near(at(s.base_at), base);
        // a central difference is exact on a quadratic: the end tangents lie along the rails
        let h = 1e-3 * s.over.length();
        for (t, e) in [(s.over.min(), s.from), (s.over.max(), s.to)] {
            let d = (at(t + h) - at(t - h)) * (0.5 / h);
            assert!(d.cross(dir(e)).length() <= 1e-9 * d.length(), "{d:?}");
        }
        // on the face's plane, inside the triangle P X Q
        let n = (xx - pp).cross(qq - pp).normalized().unwrap().as_vec();
        for k in 0..=8 {
            let q = at(s.over.min() + s.over.length() * f64::from(k) / 8.0);
            assert!((q - pp).dot(n).abs() <= 1e-9);
        }
    }
}

#[test]
fn the_hole_closes_in_one_loop_of_sections_and_springs() {
    let (_, _, hole) = unequal(&BlendOptions::default());
    let hole = hole.unwrap();
    let n = hole.sections.len();
    for k in 0..n {
        let (sec, spr, next) = (
            &hole.sections[k],
            &hole.springs[k],
            &hole.sections[(k + 1) % n],
        );
        assert_eq!(spr.from, sec.edge);
        assert_eq!(spr.to, next.edge);
        near(spr.ends[0], sec.ends[1]);
        near(spr.ends[1], next.ends[0]);
        assert_eq!(spr.faces, [sec.faces[1]; 2]);
        assert_eq!(spr.faces[1], next.faces[0]);
        assert_eq!(hole.setbacks[k].edge, sec.edge);
    }
    // the same bytes on a rerun
    let (_, _, again) = unequal(&BlendOptions::default());
    assert_eq!(format!("{hole:?}"), format!("{:?}", again.unwrap()));
}

#[test]
fn a_setback_at_the_least_is_short_and_one_just_past_is_open() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let plan = planned(&body, &asks);
    let corner = corner_of(&plan, 3);
    // x's least is 3, z's rail on y = 10: asked there, the rails cross at their ends, so it
    // does not reach past the crossing (the pin's `RailsCross`, #28329)
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(3.0),
        }],
        ..BlendOptions::default()
    };
    let err = setback_hole(&body, &plan, &asks, corner, &opts).unwrap_err();
    let HoleError::Setback(SetbackError::TooShort { edge, least }) = err else {
        panic!("{err:?}")
    };
    assert_eq!(edge, x);
    assert!((least.mm() - 3.0).abs() < 1e-9, "{least:?}");
    assert_eq!(err.kind(), ErrorKind::Refused);
    // just past it (the pin's least to try, a millionth past) the hole is placed at once: the
    // spring from x to z has its room, and the open scale is the grid's first
    let past = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(3.000_003),
        }],
        ..BlendOptions::default()
    };
    let found = open_scale(&body, &plan, &asks, corner, &past, ScaleGrid::THOUSANDTHS).unwrap();
    assert_eq!(
        found.found,
        ScaleFound::At {
            index: 1000,
            scale: 1.0,
            claim: ScaleClaim::Proved(ScaleProof::GridStart),
        }
    );
    let hole = setback_hole(&body, &plan, &asks, corner, &past).unwrap();
    for (e, d) in [(x, 3.000_003), (y, 3.5), (z, 4.5)] {
        let s = hole.setbacks.iter().find(|s| s.edge == e).unwrap();
        assert!((s.chosen.mm() - d).abs() <= 1e-12, "{e:?}");
    }
    // at the default setbacks the hole is open at the grid's first scale
    let first = open_scale(
        &body,
        &plan,
        &asks,
        corner,
        &BlendOptions::default(),
        ScaleGrid::THOUSANDTHS,
    )
    .unwrap();
    assert_eq!(
        first.found,
        ScaleFound::At {
            index: 1000,
            scale: 1.0,
            claim: ScaleClaim::Proved(ScaleProof::GridStart),
        }
    );
    assert_eq!(first.attempts, 1);
}

/// The block with its corner vertex at `(10, 10, 10)` moved by `(u, w, t)`, its accuracy
/// holding the edges' ends: a tolerant vertex, off the lines of the edges it ends (as a join
/// that merged two crossings leaves one, row `PF5999`). The x edge's line stays
/// `y = z = 10`, so `v`'s foot on it is `(10 + u, 10, 10)`, `(10, 10 + w, 10)` on y's and
/// `(10, 10, 10 + t)` on z's.
fn tolerant_block(u: f64, w: f64, t: f64) -> Brep {
    let body = block();
    let doc = Document::default();
    let v = body
        .vertices()
        .find(|x| (x.point() - p(10.0, 10.0, 10.0)).length() < 1e-9)
        .unwrap()
        .id();
    let mut draft = body.edit();
    let record = draft.vertex_mut(v).unwrap();
    record.point = p(10.0 + u, 10.0 + w, 10.0 + t);
    record.accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(4.0 * (u.abs() + w.abs() + t.abs()))).unwrap(),
        basis: Basis::Measured,
    }));
    draft.finish(&doc).unwrap().0
}

/// x asked `d` at the tolerant corner (not at its far end), rounds 1, 2 and 3 along x, y and z.
fn tolerant_hole(body: &Brep, d: f64) -> Result<SetbackHole, HoleError> {
    let [x, y, z] = corner_edges(body);
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let plan = planned(body, &asks);
    let corner = corner_of(&plan, 3);
    // at the tolerant corner only: the far end keeps its own claim
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: Some(corner.vertex()),
            distance: mm(d),
        }],
        ..BlendOptions::default()
    };
    setback_hole(body, &plan, &asks, corner, &opts)
}

#[test]
fn a_tolerant_corner_s_least_is_measured_from_each_edge_s_own_foot() {
    // z's rail on y = 10 is the line x = 7; x's setbacks run from its foot at x = 10 + u, so
    // the rails cross 3 + u along x, wherever the vertex stands off y's and z's lines. Asked
    // a twentieth of the vertex's offset either side of that crossing (well past the
    // crossing's millionth), x is short before it and placed past it; a least taken from a
    // common origin at the vertex would misplace it by the offset
    for (u, w, t) in [(1e-4, -6e-5, 3e-5), (-1e-4, 6e-5, -3e-5)] {
        let body = tolerant_block(u, w, t);
        let [x, ..] = corner_edges(&body);
        let crossing = 3.0 + u;
        let err = tolerant_hole(&body, crossing - 5e-6).unwrap_err();
        let HoleError::Setback(SetbackError::TooShort { edge, least }) = err else {
            panic!("u {u}: {err:?}")
        };
        assert_eq!(edge, x);
        assert!((least.mm() - crossing).abs() < 1e-9, "u {u}: {least:?}");
        let hole = tolerant_hole(&body, crossing + 5e-6).unwrap();
        let s = hole.setbacks.iter().find(|s| s.edge == x).unwrap();
        assert!((s.chosen.mm() - (crossing + 5e-6)).abs() <= 1e-12, "u {u}");
        // x's section stands on its line, `chosen` from the foot
        let section = hole.sections.iter().find(|c| c.edge == x).unwrap();
        let SectionForm::Arc { centre, .. } = section.form else {
            panic!("u {u}: {:?}", section.form)
        };
        near(centre, p(10.0 + u - (crossing + 5e-6), 9.0, 9.0));
    }
}

#[test]
fn a_tolerant_corner_s_room_is_the_edge_less_its_margin() {
    // x's far end at (0, 10, 10) claims nothing (its rails there are square to x, so they
    // cut x's round at its end): x's room is the edge's length from the foot, 10 + u, less
    // the thousand tolerances its setbacks keep short of it, to the vertex's offset squared
    let (u, w, t) = (1e-4, -6e-5, 3e-5);
    let body = tolerant_block(u, w, t);
    let [x, ..] = corner_edges(&body);
    let room = 10.0 + u - 1000.0 * body.resolution().zone().mm();
    let err = tolerant_hole(&body, room + 1e-6).unwrap_err();
    let HoleError::Setback(SetbackError::TooLong { edge, largest }) = err else {
        panic!("{err:?}")
    };
    assert_eq!(edge, x);
    assert!((largest.mm() - room).abs() < 1e-8, "{largest:?} != {room}");
    // just inside the room, the setback is not refused as long
    if let Err(HoleError::Setback(e)) = tolerant_hole(&body, room - 1e-6) {
        panic!("{e:?}")
    }
}

#[test]
fn a_search_on_an_unproven_predicate_says_the_scale_is_not_proved() {
    let grid = ScaleGrid::THOUSANDTHS;
    // monotone, but not proved so: the least is found and still not claimed
    let mut tested = Vec::new();
    let found = search_scale(grid, Monotone::unproven(), |k| {
        tested.push(k);
        Ok::<_, ()>(k >= 1.234)
    })
    .unwrap();
    let ScaleFound::At { index, claim, .. } = found.found else {
        panic!("{found:?}")
    };
    assert_eq!(index, 1234);
    assert_eq!(claim, ScaleClaim::Unproven(ScaleWhy::NotMonotone));
    assert!(found.attempts <= 12);
    assert_eq!(tested.len(), found.attempts as usize);
    // the bracket's ends were both tested
    assert!(tested.contains(&1.234) && tested.contains(&1.233));
    // not monotone: true on [1.1, 1.2) and from 1.7; the answer holds, its neighbour below
    // fails, and it is not the least (1.1), as the claim says it need not be
    let odd = |k: f64| (1.1..1.2).contains(&k) || k >= 1.7;
    let found = search_scale(grid, Monotone::unproven(), |k| Ok::<_, ()>(odd(k))).unwrap();
    let ScaleFound::At {
        index,
        scale,
        claim,
    } = found.found
    else {
        panic!("{found:?}")
    };
    assert!(odd(scale) && !odd(grid.scale(index - 1)));
    assert!(index > 1100);
    assert_eq!(claim, ScaleClaim::Unproven(ScaleWhy::NotMonotone));
    // nothing at the grid's last scale: two tests, not proved for the scales between
    let none = search_scale(grid, Monotone::unproven(), |_| Ok::<_, ()>(false)).unwrap();
    assert_eq!(
        none.found,
        ScaleFound::Nowhere {
            claim: ScaleClaim::Unproven(ScaleWhy::NotMonotone)
        }
    );
    assert_eq!(none.attempts, 2);
    // the predicate's error ends the search
    let err = search_scale(grid, Monotone::unproven(), |k| {
        if k > 1.5 { Err("stop") } else { Ok(false) }
    });
    assert_eq!(err, Err("stop"));
    assert!(ScaleGrid::new(2, 1, 1).is_none() && ScaleGrid::new(0, 1, 1).is_none());
}

#[test]
fn corners_the_hole_does_not_take_are_named() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    // a round ending at the corner leaves two sharp edges there (a turn's one is crossed
    // since row BL14f)
    let asks = [ask(vec![x], 1.0)];
    let plan = planned(&body, &asks);
    let err = setback_hole(
        &body,
        &plan,
        &asks,
        corner_of(&plan, 1),
        &BlendOptions::default(),
    )
    .unwrap_err();
    assert!(matches!(err, HoleError::SharpEdge { .. }), "{err:?}");
    assert_eq!(err.row(), Some("BL14g"));
    // a conic's section is no arc and no chord
    let asks = [
        BlendAsk {
            edges: vec![x],
            size: Size::Radius(mm(1.0)),
            section: Section::Conic(Rho::new(0.5).unwrap()),
        },
        ask(vec![y], 1.0),
        ask(vec![z], 1.0),
    ];
    let plan = planned(&body, &asks);
    let err = setback_hole(
        &body,
        &plan,
        &asks,
        corner_of(&plan, 3),
        &BlendOptions::default(),
    )
    .unwrap_err();
    assert_eq!(err, HoleError::NotCircle { edge: x });
    assert_eq!(err.kind(), ErrorKind::Unsupported);
}

/// Row `BL14g`'s chord: a chamfer of distances 1 (on the top face `z = 10`) and 2 (on the
/// face `y = 10`) along x meeting two rounds of radius 1 at the corner. Its section is the
/// chord between its rail ends, `(10 − s, 9, 10)` and `(10 − s, 10, 8)` at its setback
/// `s`, of length `√5`, in the plane `x = 10 − s`; the chamfer's plane holds it and x.
#[test]
fn a_chamfers_section_is_its_chord() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let faces = |e: EdgeId| -> Vec<_> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let top = faces(x).into_iter().find(|f| faces(y).contains(f)).unwrap();
    let asks = [
        BlendAsk {
            edges: vec![x],
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(1.0),
                second: mm(2.0),
                along: top,
            }),
            section: Section::Chord,
        },
        ask(vec![y], 1.0),
        ask(vec![z], 1.0),
    ];
    let plan = planned(&body, &asks);
    let hole = setback_hole(
        &body,
        &plan,
        &asks,
        corner_of(&plan, 3),
        &BlendOptions::default(),
    )
    .unwrap();
    let s = hole.sections.iter().find(|s| s.edge == x).unwrap();
    let set = hole.setbacks.iter().find(|s| s.edge == x).unwrap();
    let d = set.chosen.mm();
    let SectionForm::Chord { normal } = s.form else {
        panic!("{:?}", s.form)
    };
    near(
        Point3::new(s.along.x, s.along.y, s.along.z),
        p(-1.0, 0.0, 0.0),
    );
    for q in [p(10.0 - d, 9.0, 10.0), p(10.0 - d, 10.0, 8.0)] {
        assert!(s.ends.iter().any(|e| (*e - q).length() <= 1e-9), "{q:?}");
    }
    let Curve::Line(_) = &s.curve else {
        panic!("{:?}", s.curve)
    };
    near(s.curve.point(s.over.min()), s.ends[0]);
    near(s.curve.point(s.over.max()), s.ends[1]);
    assert!((s.over.length() - 5.0_f64.sqrt()).abs() <= 1e-12);
    assert!((s.size().mm() - 0.5 * 5.0_f64.sqrt()).abs() <= 1e-12);
    // the chamfer's plane: normal (0, 2, 1)/√5 up to sign
    assert!((normal.dot(Vec3::new(0.0, 2.0, 1.0)).abs() - 5.0_f64.sqrt()).abs() <= 1e-12);
    let (o, n) = s.plane();
    assert!((o.x - (10.0 - d)).abs() <= 1e-12 && (n.x.abs() - 1.0).abs() <= 1e-12);
    // the rounds' sections are still arcs, and the loop closes
    assert_eq!(hole.sections.len(), 3);
    assert_eq!(hole.springs.len(), 3);
    for s in hole.sections.iter().filter(|s| s.edge != x) {
        assert!(matches!(s.form, SectionForm::Arc { .. }), "{:?}", s.form);
    }
}
