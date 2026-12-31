// Written for solidcorex. Apache-2.0.
//! Which two pieces of a round are one roll-on off a face and back ([`super::Planned::backs`]), read
//! on a disc of radius 50 and height 40, its rims rounded 6, with a pipe of radius 12 through (35, 0,
//! 20) along y. The foot's round is over each rim from some 45.3 to 50 degrees round the disc, so its seam
//! is beside that stretch at 45, one link rolling off and back, and in it at 47.7, where two links meet.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::{BlendAsk, Size};

fn rounds(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

fn cylinder(at: Point3, z: Vec3, x: Vec3, r: f64, h: f64) -> Brep {
    let (mut cx, doc) = (PlainCx::new(), Document::default());
    let f = Frame::new(at, z, x).unwrap();
    scx_make::cylinder(&f, Length::from_mm(r), Length::from_mm(h), &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The body and the edges between the two cylinders' sides.
fn piped(seam: f64) -> (Brep, Vec<EdgeId>) {
    let (mut cx, doc) = (PlainCx::new(), Document::default());
    let disc = cylinder(
        Point3::ORIGIN,
        Vec3::Z,
        Vec3::new(1.0, fmath::tan(seam.to_radians()), 0.0),
        50.0,
        40.0,
    );
    let rims: Vec<EdgeId> = (disc.edges())
        .filter(|e| {
            let mut on = e.fins().map(|f| f.face);
            on.next() != on.next()
        })
        .map(scx_brep::Edge::id)
        .collect();
    let disc = crate::blend(&disc, &rounds(rims, 6.0), &mut cx.cx(&doc))
        .unwrap()
        .done
        .body;
    let from = Point3::new(35.0, 0.0, 20.0);
    let pipe = cylinder(from, Vec3::Y, Vec3::X, 12.0, 90.0);
    let body = boolean(&disc, &pipe, BooleanOp::Union, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let foot = (body.edges())
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            let side = |f| matches!(body.face(f).unwrap().surface(), Surface::Cylinder(_));
            on.first() != on.last() && on.into_iter().all(side)
        })
        .map(scx_brep::Edge::id)
        .collect();
    (body, foot)
}

fn named(mut all: Vec<super::Back>) -> Vec<super::Back> {
    for b in &mut all {
        b.edges.sort_unstable();
    }
    all.sort_unstable_by_key(|b| b.boundary);
    all
}

/// The roll-ons of `chain`, its seams as they stand now.
fn read(chain: &super::Planned, body: &Brep, units: usize) -> Result<Vec<super::Back>, ()> {
    let mut chain = chain.clone();
    chain.rolls = super::rolls::Rolls::of(super::steps(&chain.seams), || Ok::<(), ()>(()))?;
    let mut left = units;
    chain.backs(body, &mut || {
        left = left.checked_sub(1).ok_or(())?;
        Ok(())
    })
}

fn planned(body: &Brep, foot: Vec<EdgeId>) -> super::Planned {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let tol = body.resolution().approx();
    let plan = crate::plan::plan(body, &rounds(foot, 2.1), tol, &mut budget, &stop).unwrap();
    let [chain] = plan.chains() else {
        panic!("one chain");
    };
    chain.clone()
}

/// The pieces are found whatever order they are stored in, each asked for once, and a refusal to pay
/// ends it.
#[test]
fn pieces_meet_in_any_order() {
    for (seam, meet) in [(45.0, 0), (47.7, 4)] {
        let (body, foot) = piped(seam);
        let mut chain = planned(&body, foot);
        assert_eq!(chain.seams.iter().filter(|s| s.meets).count(), meet);
        let n = chain.seams.len();
        // over each rim once
        let want = named(read(&chain, &body, n).unwrap());
        assert_eq!(want.len(), 2, "{want:?}");
        assert_ne!(want[0].boundary, want[1].boundary);
        assert!(read(&chain, &body, n - 1).is_err());
        for _ in 0..n {
            chain.seams.rotate_left(1);
            assert_eq!(named(read(&chain, &body, n).unwrap()), want);
            chain.seams.reverse();
            assert_eq!(named(read(&chain, &body, n).unwrap()), want);
            chain.seams.reverse();
        }
    }
}

/// A piece that is there twice, or beside another that names the same run: which of the two meets the
/// piece of the other link is not told, wherever they stand, and the other rim keeps its own.
#[test]
fn a_piece_that_two_could_meet_is_not_taken() {
    let (body, foot) = piped(47.7);
    let mut chain = planned(&body, foot);
    let n = chain.seams.len();
    let want = named(read(&chain, &body, n).unwrap());
    let once = chain.seams.clone();
    for s in once.iter().filter(|s| s.meets) {
        let left: Vec<_> = (want.iter().copied())
            .filter(|b| b.boundary != s.boundary)
            .collect();
        assert_eq!(left.len(), 1);
        let mut beside = *s;
        beside.at.rail = 1 - beside.at.rail;
        for more in [*s, beside] {
            for place in 0..=n {
                chain.seams.clone_from(&once);
                chain.seams.insert(place, more);
                assert_eq!(named(read(&chain, &body, n + 1).unwrap()), left, "{more:?}");
            }
        }
    }
}
