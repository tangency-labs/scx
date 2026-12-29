// Written for solidcorex. Apache-2.0.
//! Rows PF11509 and PF11524: what is asked of every edge of a finished body beside a coil's walls,
//! read by the coil's own sweep. A round groove of one turn at pitch 120 in a rod: its two long
//! edges are creases that turn nowhere, and are asked for within a stated work. A straight-sided
//! star swept up under a twist has a screw's walls too: the rails of a round on it are smooth.
#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{
    BodyqError, Join, JoinTolerances, Tangency, crease_turns, join, seam_stations,
    tangent_all_along,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::{Orientation, PathFrame, Shape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, PathPiece, PathSeg, PointPath, sweep_helix, sweep_point_path};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// Beside a screw `seam_stations` gives as many stations as asked, five units each, and a count too
/// large to hold ends at the grant or the stop.
fn stations_end_at_the_grant(body: &Brep, edge: EdgeId) {
    let ask = |count: usize, grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let made = seam_stations(body, edge, count, &mut budget, stop);
        (made.map(|s| s.len()), budget.used())
    };
    let (stop, set) = (Stop::new(), Stop::new());
    set.set();
    let (none, walked) = ask(0, u64::MAX, &stop);
    assert_eq!(none, Ok(0));
    for count in [1, 7] {
        let units = walked + 5 * count as u64;
        assert_eq!(ask(count, u64::MAX, &stop), (Ok(count), units));
        assert!(ask(count, units - 1, &stop).0.is_err());
    }
    for count in [0, 1, usize::MAX] {
        for grant in [0, walked - 1] {
            let (made, _) = ask(count, grant, &stop);
            assert!(
                matches!(made, Err(BodyqError::Exhausted { .. })),
                "{made:?}"
            );
        }
        assert_eq!(ask(count, u64::MAX, &set), (Err(BodyqError::Cancelled), 0));
    }
    let (made, _) = ask(usize::MAX, walked + 1000, &stop);
    assert!(
        matches!(made, Err(BodyqError::Exhausted { .. })),
        "{made:?}"
    );
}

#[test]
fn the_long_edges_of_a_coil_cut_are_creases_that_turn_nowhere() {
    let (doc, mut own) = (Document::default(), PlainCx::new());
    let cx = &mut own.cx(&doc);
    let mm = Length::from_mm;
    let rod = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(40.0), cx).unwrap();
    let ring = vec![Segment::circle(
        Point2::new(10.0, 0.0),
        0.25,
        Sense::Forward,
    )];
    let section = Region::new(ring, Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let helix = Helix {
        pitch: 120.0,
        turns: 1.0,
        law: &[],
    };
    let coil = sweep_helix(&section, &plane, Point3::ORIGIN, Vec3::Z, &helix, cx).unwrap();
    let cut = boolean(&rod.body, &coil.body, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let within = JoinTolerances {
        gap: mm(1e-3),
        angle: 0.0087,
        curvature: 1e-3,
    };
    let (mut budget, stop, mut long) = (Budget::unlimited(), Stop::new(), 0);
    for e in cut.edges() {
        let is = |f, k: fn(&Surface) -> bool| k(cut.face(f).unwrap().surface());
        let beside = |k| e.fins().any(|fin| is(fin.face, k));
        if !beside(|s| matches!(s, Surface::Procedural(_)))
            || !beside(|s| matches!(s, Surface::Cylinder(_)))
        {
            continue;
        }
        long += 1;
        let turns = crease_turns(&cut, e.id(), within.angle, &mut budget, &stop).unwrap();
        assert!(turns.turns.is_empty(), "{turns:?}");
        let (set, before) = (Stop::new(), budget.used());
        set.set();
        let stopped = crease_turns(&cut, e.id(), within.angle, &mut budget, &set);
        assert_eq!(stopped.unwrap_err(), BodyqError::Cancelled);
        assert_eq!(budget.used(), before, "stopped before the first sample");
        stations_end_at_the_grant(&cut, e.id());
        let smooth = join(&cut, e.id(), &within, &mut budget, &stop).unwrap();
        assert!(matches!(smooth, Join::Crease { .. }), "{smooth:?}");
    }
    assert!(long >= 2, "{long}");
    assert!(budget.used() < 8_000, "{}", budget.used());
}

#[test]
fn the_rails_of_a_round_up_a_twisted_star_are_smooth_all_along() {
    let (doc, settings) = (
        Document::default(),
        Settings::new().with_proofs(Proofs::Sample),
    );
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let third = core::f64::consts::FRAC_PI_3;
    let corner = |i: u32| {
        let r = if i.is_multiple_of(2) { 12.0 } else { 7.0 };
        let a = f64::from(i) * third / 2.0;
        Point2::new(r * fmath::cos(a), r * fmath::sin(a))
    };
    let sides = (0..12).map(|i| Segment::line(corner(i), corner((i + 1) % 12)));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let up = PathSeg::Line {
        a: Point3::ORIGIN,
        b: Point3::new(0.0, 0.0, 20.0),
    };
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![up])],
    };
    let twist = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist: third,
        end_scale: 1.0,
    });
    let mut budget = Budget::unlimited();
    let star = sweep_point_path(&region, &Frame::WORLD, &path, &twist, cx, &mut budget).unwrap();
    // the first point's edge has turned by half the twist half way up
    let half = Point3::new(12.0 * fmath::cos(third / 2.0), 6.0, 10.0);
    let edge = (star.body.edges())
        .find(|e| (e.middle().unwrap() - half).length() < 1e-3)
        .unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let round = blend(&star.body, &[ask], cx).unwrap().done.body;
    let (mut budget, mut smooth) = (Budget::unlimited(), 0);
    for e in round.edges() {
        match tangent_all_along(&round, e.id(), 0.0087, &mut budget, &stop).unwrap() {
            Tangency::Tangent { .. } => smooth += 1,
            Tangency::NotTangent { .. } => {}
            open @ Tangency::Undecided { .. } => panic!("{open:?}"),
        }
    }
    assert_eq!(smooth, 2, "the round's two rails, and no other edge");
    assert!(budget.used() < 1_000, "{}", budget.used());
}
