// Written for solidcorex. Apache-2.0.
//! #652. Move the operands before the Boolean. A point of tangency must still admit a
//! closed solid, a proved shell sign, a decided face check and a display mesh.

#![allow(clippy::unwrap_used, clippy::panic)]
// The independent volume formula and the 37 degree input seam.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_base::hash::mix;
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Contacts, Finding, Scope, check, contract};
use scx_curve::Curve;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::{cylinder, sphere};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn place(distance: f64, turned: bool) -> Affine {
    let origin = Point3::new(distance, -0.7 * distance, 0.3 * distance);
    if !turned {
        return Affine::from_axes(X, Y, Z, origin);
    }
    Affine::from_axes(
        Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0),
        Vec3::new(-0.6, 0.8 * 12.0 / 13.0, 0.8 * 5.0 / 13.0),
        Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0),
        origin,
    )
}

fn moved(b: Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = b.into_draft();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

fn verify(pair: [Brep; 2], op: BooleanOp, touch: Point3, expected: f64, modes: &[Proofs]) {
    let [a, b] = pair;
    let doc = Document::default();
    let stop = Stop::new();
    for &proofs in modes {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&a, &b, op, &mut cx).unwrap().body;
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
        for edge in body.edges() {
            if matches!(edge.shape(), EdgeShape::Curve { .. }) {
                assert_eq!(edge.fins().len(), 2);
            }
        }
        let acc = RelAccuracy::new(1e-9).unwrap();
        let mut budget = Budget::unlimited();
        let volume = scx_mass::volume(&body, acc, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value;
        assert!(
            (volume - expected).abs() <= 1e-6,
            "{proofs:?} at {touch:?}: {volume} vs {expected}"
        );
        // Read both results afresh under Prove, including a build made under Sample.
        let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(
            found.undecided.is_empty(),
            "{proofs:?} at {touch:?}: {:?}, node record {:?}",
            found.undecided,
            body.vertices()
                .find(|v| v.point().distance(touch) <= body.resolution().zone().mm())
                .map(|v| (v.id(), v.accuracy().map(|r| r.acc.length().mm())))
        );
        for finding in found.list {
            let Finding::VertexNotManifold { vertex, pieces: 2 } = finding else {
                panic!("{proofs:?} at {touch:?}: {finding:?}");
            };
            assert!(
                body.vertex(vertex).unwrap().point().distance(touch)
                    <= body.resolution().zone().mm()
            );
        }
        contract(&body, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap_or_else(|e| {
            let bounds = scx_mass::enclose_volume(&body, expected / 2.0, &mut budget, &stop);
            panic!("{proofs:?} at {touch:?}: {e:?}, enclosure {bounds:?}");
        });
        let chord = (body.span() * 2e-4).max(2e-5);
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let mesh = tessellate(&body, &spec, &mut budget, &stop).unwrap_or_else(|e| {
            let bounds = scx_mass::enclose_volume(&body, expected / 2.0, &mut budget, &stop);
            panic!("{proofs:?} at {touch:?}: {e:?}, enclosure {bounds:?}");
        });
        let o = *mesh.positions.first().unwrap();
        let drawn: f64 = mesh
            .triangles
            .iter()
            .map(|t| {
                let [p, q, r] = t.map(|i| *mesh.positions.get(i as usize).unwrap() - o);
                p.dot(q.cross(r)) / 6.0
            })
            .sum();
        let area = scx_mass::area(&body, acc, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value;
        assert!(
            (drawn - volume).abs() <= area * chord + 1e-6,
            "{drawn} vs {volume}"
        );
    }
}

const BOTH: &[Proofs] = &[Proofs::Sample, Proofs::Prove];

fn drum(distance: f64, turned: bool, seam: Vec3, modes: &[Proofs]) {
    let doc = Document::default();
    let by = place(distance, turned);
    let rod = |p, z, x, r| {
        let frame = Frame::new(p, z, x).unwrap();
        cylinder(&frame, Length::from_mm(r), Length::from_mm(40.0), &doc)
            .unwrap()
            .body
    };
    let a = rod(Point3::new(0.0, 0.0, -20.0), Z, X, 15.0);
    let b = rod(Point3::new(-20.0, 10.0, 0.0), X, seam, 5.0);
    // The removed rectangles have area 4 (15-y) sqrt((y+15)(y-5)).
    // Integrate with u = y+5 from 10 to 20.
    let removed = 400.0 * 300.0_f64.sqrt() - 4000.0 * 2.0_f64.acosh();
    verify(
        [a, b].map(|b| moved(b, &by)),
        BooleanOp::Subtract,
        by.apply(Point3::new(0.0, 15.0, 0.0)),
        9000.0 * PI - removed,
        modes,
    );
}

#[test]
fn tangent_bore() {
    for d in [1e3, 1e4] {
        drum(d, false, Y, BOTH);
    }
}

#[test]
fn distant_bore() {
    for d in [1e5, 1e6] {
        drum(d, false, Y, BOTH);
    }
}

// Keep the two marches independent in CI. A failure under Sample must not
// prevent the same placement from being built and checked under Prove.
fn turned(modes: &[Proofs]) {
    for d in [1e3, 1e4, 1e5] {
        drum(d, true, Y, modes);
    }
}

fn off_seam(modes: &[Proofs]) {
    let (sin, cos) = 37.0_f64.to_radians().sin_cos();
    for seam in [Vec3::new(0.0, cos, sin), Z, -Y] {
        drum(1e5, true, seam, modes);
    }
}

#[test]
fn turned_tangent_bore() {
    turned(&[Proofs::Sample]);
}

#[test]
fn turned_tangent_bore_proved() {
    turned(&[Proofs::Prove]);
}

#[test]
fn most_distant_turned_bore() {
    drum(1e6, true, Y, &[Proofs::Sample]);
}

#[test]
fn most_distant_turned_bore_proved() {
    drum(1e6, true, Y, &[Proofs::Prove]);
}

#[test]
fn turned_bore_with_the_seam_off_the_node() {
    off_seam(&[Proofs::Sample]);
}

#[test]
fn turned_bore_with_the_seam_off_the_node_proved() {
    off_seam(&[Proofs::Prove]);
}

#[test]
fn viviani() {
    let doc = Document::default();
    let at = |x, z| Frame::new(Point3::new(x, 0.0, z), Z, X).unwrap();
    let ball = sphere(&at(0.0, 0.0), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let rod = cylinder(
        &at(5.0, -15.0),
        Length::from_mm(5.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    // In polar coordinates the common solid extends to radius 10 cos(theta)
    // for -pi/2 <= theta <= pi/2, between the two hemispheres.
    let expected = 2000.0 / 3.0 * (PI - 4.0 / 3.0);
    for d in [1e3, 1e4, 1e5, 1e6] {
        let by = place(d, false);
        verify(
            [ball.clone(), rod.clone()].map(|b| moved(b, &by)),
            BooleanOp::Intersect,
            by.apply(Point3::new(10.0, 0.0, 0.0)),
            expected,
            BOTH,
        );
    }
}

fn rod(base: Point3, z: Vec3, x: Vec3, r: f64, h: f64, by: &Affine) -> Brep {
    let frame = Frame::new(base, z, x).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    let made = cylinder(&frame, r, h, &Document::default());
    moved(made.unwrap().body, by)
}

/// The drum and the bar that touches it from inside, 100 m out and turned, and their placement.
fn far_pair() -> ([Brep; 2], Affine) {
    let by = place(1e5, true);
    let a = rod(Point3::new(0.0, 0.0, -20.0), Z, X, 15.0, 40.0, &by);
    let b = rod(Point3::new(-20.0, 10.0, 0.0), X, Y, 5.0, 40.0, &by);
    ([a, b], by)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let got = boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc));
    got.unwrap().body
}

fn at_touch(body: &Brep, by: &Affine) -> scx_brep::VertexId {
    let touch = by.apply(Point3::new(0.0, 15.0, 0.0));
    let zone = body.resolution().zone().mm();
    let mut at = (body.vertices()).filter(|v| v.point().distance(touch) <= zone);
    at.next().unwrap().id()
}

/// The drum less the bar, its placement, and the vertex at the touch.
fn far_drum() -> (Brep, Affine, scx_brep::VertexId) {
    let ([a, b], by) = far_pair();
    let body = cut(&a, &b);
    let vertex = at_touch(&body, &by);
    (body, by, vertex)
}

/// The one run noted at `v`, of walls that two faces of the body lie on, at the vertex.
fn the_run(body: &Brep, v: scx_brep::VertexId) -> f64 {
    let v = body.vertex(v).unwrap();
    let [run] = v.crossing_runs() else {
        panic!("{:?}", v.crossing_runs());
    };
    assert_eq!(run.at(), v.point());
    let walls = run.walls().map(scx_surface::Surface::Cylinder);
    for w in &walls {
        assert!(body.faces().any(|f| f.surface() == w));
    }
    let [a, b] = &walls;
    assert!(run.is_of(v.point(), [a, b]) && run.is_of(v.point(), [b, a]));
    run.length().mm()
}

/// The crossings found and left open by the full check.
fn crossings(body: &Brep) -> [usize; 2] {
    let got = check(
        body,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    let found = got.list.iter();
    let found = found.filter(|f| matches!(f, Finding::FacesCross { .. }));
    [found.count(), got.undecided.len()]
}

/// The run at the touch is noted apart from the vertex's accuracy, which states nothing. It moves,
/// shrinks and grows with the body, whose check finds no crossing at any size, and a map that is no
/// similarity leaves it out.
#[test]
fn the_run_is_of_the_crossing_and_moves_with_the_body() {
    let (body, by, v) = far_drum();
    assert!(body.vertices().all(|v| v.accuracy().is_none()));
    let first = the_run(&body, v);
    assert!((1e-5..1e-2).contains(&first), "{first:e}");
    let touch = body.vertex(v).unwrap().point();
    let sized = |f: f64| Affine::uniform_scaling(touch, f).unwrap();
    let mirror = Affine::from_axes(-X, Y, Z, Point3::ORIGIN);
    for (map, size) in [
        (by.inverse().unwrap(), 1.0),
        (mirror, 1.0),
        (sized(0.5), 0.5),
        (sized(2.0), 2.0),
        (sized(3.0), 3.0),
    ] {
        let b = moved(body.clone(), &map);
        let run = the_run(&b, v);
        // Longer than the scaled run by the map's own rounding 1e5 mm out, never shorter.
        let least = size * first;
        assert!(
            run >= least * (1.0 - 1e-12) && run <= least + 1e-7,
            "{size}: {run:e}"
        );
        let stated = b.vertex(v).unwrap().accuracy();
        let zone = 1e-5 * size.max(1.0) * (1.0 + 1e-9);
        assert!(
            stated.is_none_or(|r| r.acc.length().mm() <= zone),
            "{size}: {stated:?}"
        );
        let [found, open] = crossings(&b);
        // A drum built at twice the size is left open too, for its place this far out.
        assert!(found == 0 && (open == 0 || size == 2.0), "{size}: {open}");
    }
    let doc = Document::default();
    let mut squashed = moved(body.clone(), &by.inverse().unwrap()).into_draft();
    let flat = Affine::from_axes(X * 0.5, Y, Z, Point3::ORIGIN);
    squashed.transform(&flat, &doc).unwrap();
    assert!(squashed.vertices().all(|v| v.crossing_runs().is_empty()));
    // Without the run the check says that it cannot tell, and finds nothing.
    let mut draft = body.into_draft();
    let walls = draft.vertex(v).unwrap().crossing_runs()[0].walls();
    let mut bare = scx_brep::VertexRecord::new(touch);
    let off = Point3::new(touch.x.next_up(), touch.y, touch.z);
    // One of a vertex a rounding aside is none.
    let run = scx_brep::CrossingRun::new(off, walls, Length::from_mm(first));
    bare.note_crossing_run(run.unwrap());
    *draft.vertex_mut(v).unwrap() = bare;
    let [found, open] = crossings(&draft.finish(&doc).unwrap().0);
    assert!(found == 0 && open > 0, "{found} found, {open} open");
}

/// An edge that ends 1e-4 mm off a vertex, inside a run noted there of 3e-4 and past the
/// resolution, is loose there as with no run. The same length as the vertex's accuracy hides it.
#[test]
fn a_run_reaches_no_other_edges_end() {
    use scx_num::cert::Recorded;
    let doc = Document::default();
    let stated = |mm| Recorded::measured(Length::from_mm(mm)).map(std::sync::Arc::new);
    let wall = |z, x, r| {
        let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let c =
            scx_surface::Cylinder::new(frame, Length::from_mm(r), scx_num::frame::Sense::Forward);
        c.unwrap()
    };
    let loose = |run: bool, accuracy: bool| {
        let mut d = rod(Point3::ORIGIN, Z, X, 5.0, 10.0, &Affine::IDENTITY).into_draft();
        let v = d.vertices().next().unwrap().id();
        let edges: Vec<_> = (d.edges())
            .filter(|e| e.geometry().ends.contains(&v))
            .map(scx_brep::Edge::id)
            .collect();
        for e in edges {
            d.edge_mut(e).unwrap().accuracy = stated(2e-4);
        }
        let rec = d.vertex_mut(v).unwrap();
        rec.point += X * 1e-4;
        if run {
            let walls = [wall(Z, X, 15.0), wall(X, Y, 5.0)];
            let run = scx_brep::CrossingRun::new(rec.point, walls, Length::from_mm(3e-4));
            rec.note_crossing_run(run.unwrap());
        }
        if accuracy {
            rec.accuracy = stated(3e-4);
        }
        let body = d.finish(&doc).unwrap().0;
        let got = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        (got.list.iter()).any(|f| matches!(f, Finding::LooseEdge { .. }))
    };
    assert!(loose(false, false));
    assert!(loose(true, false));
    assert!(!loose(false, true));
}

/// Bores of 5 and of 4.5 touch the drum at one point. Each cut notes its own run, and a cut elsewhere,
/// with the drum as either operand, carries it along.
#[test]
fn each_bore_at_one_touch_notes_its_own_run() {
    let ([drum, five], by) = far_pair();
    let less = rod(Point3::new(-20.0, 10.5, 0.0), X, Y, 4.5, 40.0, &by);
    let far = Point3::new(-50.0, -50.0, -50.0);
    let slab = scx_testkit::bodies::made::block(
        &Frame::new(far, Z, X).unwrap(),
        [100.0, 100.0, 40.0].map(Length::from_mm),
        &Document::default(),
    );
    let slab = moved(slab.unwrap().body, &by);
    for bore in [&five, &less] {
        let body = cut(&drum, bore);
        let run = the_run(&body, at_touch(&body, &by));
        assert_eq!(crossings(&body), [0, 0]);
        let doc = Document::default();
        let mut both = vec![cut(&body, &slab)];
        // The slab's other side, with the drum second: all of it above z = -10.
        let above = Frame::new(Point3::new(-50.0, -50.0, -10.0), Z, X).unwrap();
        let above = scx_testkit::bodies::made::block(&above, [Length::from_mm(100.0); 3], &doc);
        let above = moved(above.unwrap().body, &by);
        let mut plain = PlainCx::new();
        let kept = boolean(&above, &body, BooleanOp::Intersect, &mut plain.cx(&doc));
        both.push(kept.unwrap().body);
        for b in both {
            assert_eq!(the_run(&b, at_touch(&b, &by)), run);
            assert_eq!(crossings(&b), [0, 0]);
        }
    }
}

/// Where a corner of one operand is a corner of the other, the vertex left has the runs noted at
/// both, whichever comes first, and none that is of another point.
#[test]
fn a_shared_corner_keeps_the_runs_of_both() {
    let doc = Document::default();
    let wall = |r| {
        let frame = Frame::new(Point3::ORIGIN, Z, X).unwrap();
        let c =
            scx_surface::Cylinder::new(frame, Length::from_mm(r), scx_num::frame::Sense::Forward);
        c.unwrap()
    };
    let run = |at, r| {
        let run = scx_brep::CrossingRun::new(at, [wall(15.0), wall(r)], Length::from_mm(1e-4));
        run.unwrap()
    };
    let cube = |side: f64, runs: &[scx_brep::CrossingRun]| {
        let frame = Frame::new(Point3::ORIGIN, Z, X).unwrap();
        let made = scx_testkit::bodies::made::block(&frame, [Length::from_mm(side); 3], &doc);
        let mut d = made.unwrap().body.into_draft();
        let v = d.vertices().find(|v| v.point() == Point3::ORIGIN);
        let v = v.unwrap().id();
        for &r in runs {
            d.vertex_mut(v).unwrap().note_crossing_run(r);
        }
        d.finish(&doc).unwrap().0
    };
    let [own, other] = [5.0, 4.0].map(|r| run(Point3::ORIGIN, r));
    let aside = run(Point3::new(1e-6, 0.0, 0.0), 3.0);
    let (big, small) = (cube(10.0, &[own]), cube(5.0, &[other, aside]));
    let mut plain = PlainCx::new();
    let got = boolean(&big, &small, BooleanOp::Intersect, &mut plain.cx(&doc));
    let got = got.unwrap().body;
    let at = got
        .vertices()
        .find(|v| v.point() == Point3::ORIGIN)
        .unwrap();
    assert_eq!(at.crossing_runs(), [own, other]);
}

/// A hash of the bits of a body's points, noted runs and curves, in the order the body has them: of a
/// spline its knots, points and weights, of any other curve its ends and its middle.
fn digest(body: &Brep) -> u64 {
    let mut words = Vec::new();
    let mut add = |xs: &[f64]| words.extend(xs.iter().map(|x| x.to_bits()));
    for v in body.vertices() {
        add(&v.point().to_array());
        for run in v.crossing_runs() {
            add(&run.at().to_array());
            add(&[run.length().mm()]);
        }
    }
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let over = [interval.min(), interval.mid(), interval.max()];
        add(&over);
        if let Curve::Nurbs(c) = curve {
            add(c.knots());
            add(c.points().as_flattened());
            add(c.weights().unwrap_or_default());
        } else {
            for t in over {
                add(&curve.point(t).to_array());
            }
        }
    }
    mix(&words)
}

/// The far drum less its bar on a grant of `limit` units, and the work reported.
fn granted(proofs: Proofs, limit: u64, stop: &Stop) -> Result<(Brep, u64), BooleanError> {
    let ([a, b], _) = far_pair();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs).with_budget(limit);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    boolean(&a, &b, BooleanOp::Subtract, &mut cx).map(|r| (r.body, r.report.work))
}

/// Without a limit the drum is to the bit what it was while the run's trace had half of the budget
/// left: both hashes were taken on main at f8248331d6.
#[test]
fn the_drum_without_a_limit_is_the_same_to_the_bit() {
    let made = [Proofs::Sample, Proofs::Prove]
        .map(|proofs| digest(&granted(proofs, u64::MAX, &Stop::new()).unwrap().0));
    assert_eq!(
        made,
        [0x5f4f_c32c_f89b_bd04, 0x3971_3364_04cb_bf8c],
        "{made:#018x?}"
    );
}

/// The Boolean pays for the run it measures: with any grant it makes the same body, with its run, or
/// says that it is out of budget, and a stop ends it. In Sample the run has a trace of its own, and
/// a grant from a third of the whole work to more than all of it once made the body without the run.
#[test]
fn a_short_grant_makes_the_same_drum_or_none() {
    let by = place(1e5, true);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (whole, work) = granted(proofs, u64::MAX, &Stop::new()).unwrap();
        let want = digest(&whole);
        the_run(&whole, at_touch(&whole, &by));
        // The whole work is used up exactly at its end, and a unit less is short of it.
        let near = [work - 1, work, work + 1];
        let quarters = (1..=8).map(|k| work * k / 4);
        let powers = (4..=26).map(|i| 1 << i);
        for limit in near.into_iter().chain(quarters).chain(powers) {
            match granted(proofs, limit, &Stop::new()) {
                Ok((body, _)) => {
                    assert_eq!(digest(&body), want, "{proofs:?} {limit}");
                    the_run(&body, at_touch(&body, &by));
                    assert!(limit >= work, "{proofs:?} {limit}");
                }
                Err(e) => {
                    assert_eq!(e, BooleanError::Exhausted { limit }, "{proofs:?}");
                    assert!(limit < work, "{proofs:?} {limit}");
                }
            }
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            granted(proofs, u64::MAX, &stop),
            Err(BooleanError::Cancelled)
        ));
    }
}

/// A cut 1e-4 mm beside the touch, nearer than the recorded run and ten times the resolution, is
/// its own cut: it is not joined to the touch's vertex, and nothing is removed for it.
#[test]
fn a_cut_nearer_than_the_run_is_not_joined_to_the_touch() {
    let (body, by, v) = far_drum();
    let q = 1e-4;
    assert!(the_run(&body, v) > q);
    let doc = Document::default();
    let frame = Frame::new(Point3::new(q, -50.0, -50.0), Z, X).unwrap();
    let block = scx_testkit::bodies::made::block(&frame, [Length::from_mm(100.0); 3], &doc);
    let block = moved(block.unwrap().body, &by);
    let volume = |b: &Brep| {
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let acc = RelAccuracy::new(1e-10).unwrap();
        let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
        v.unwrap().value
    };
    // The slab between the touch and the cut: the drum's section there, 30 by 40, less the bore's.
    let slab = (1200.0 - 25.0 * PI) * q;
    let half = 0.5 * volume(&body);
    for (op, expected) in [
        (BooleanOp::Intersect, half - slab),
        (BooleanOp::Subtract, half + slab),
    ] {
        let cut = boolean(&body, &block, op, &mut PlainCx::new().cx(&doc)).unwrap();
        let removed = (cut.report.warnings.iter())
            .any(|w| matches!(w.kind, scx_brep::op::WarningKind::FeatureRemoved { .. }));
        assert!(!removed, "{op:?}: {:?}", cut.report.warnings);
        // The touch and the cut's two places beside it are three vertices, or two where the
        // touch is not in the part.
        let touch = body.vertex(v).unwrap().point();
        let near = cut.body.vertices();
        let near = near.filter(|x| x.point().distance(touch) <= 1e-2).count();
        assert_eq!(
            near,
            if op == BooleanOp::Subtract { 3 } else { 2 },
            "{op:?}"
        );
        let got = volume(&cut.body);
        assert!(
            (got - expected).abs() <= 1e-6,
            "{op:?}: {got} for {expected}"
        );
    }
}

/// The work of a drum with several touching bores is the bores' own, each decided within 2^20
/// units or so. A check cut short of it leaves crossings undecided and never calls them clear.
#[test]
fn touching_bores_are_decided_within_their_work() {
    let doc = Document::default();
    let by = place(1e5, true);
    let mut body = rod(Point3::new(0.0, 0.0, -30.0), Z, X, 15.0, 60.0, &by);
    for z in [6.0, 19.0] {
        let bore = rod(Point3::new(-20.0, 10.0, z), X, Y, 5.0, 40.0, &by);
        body = cut(&body, &bore);
    }
    // The crossings the check finds and leaves open within `budget`; `None` where it stops.
    let within = |budget: u64| {
        let (settings, stop) = (Settings::new().with_budget(budget), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = check(&body, &mut cx, Scope::Full).ok()?;
        let crossed = |f: &&Finding| matches!(f, Finding::FacesCross { .. });
        Some([got.list.iter().filter(crossed).count(), got.undecided.len()])
    };
    assert_eq!(within(1 << 22), Some([0, 0]));
    for short in [1 << 10, 1 << 14] {
        let got = within(short);
        assert!(
            got.is_none_or(|[found, open]| found == 0 && open > 0),
            "{short}: {got:?}"
        );
    }
}
