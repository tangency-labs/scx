// Written for solidcorex. Apache-2.0.
//! What the sides read rest on is kept once and asked once, however many faces rest on it.

use std::collections::BTreeMap;

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::super::Work;
use super::super::outside::tests::{assembler, circle, edge, face};
use super::{Doubt, Neighbours, Resting};
use crate::ShellRole;
use crate::assemble::Assembler;
use crate::import::{BuildError, Note, Waits};

/// A drum with `n` by `n` places in its top, by turns a round hollow in a ball of radius 5 and a
/// blind hole of radius 3 whose wall has its sense and its loops both wrong. The top lies a hair
/// below their rims, so it tells nothing for certain and all the balls are told together, by the
/// walls. Returns the balls' entities.
fn mixed_drum(asm: &mut Assembler<'_>, n: u32) -> Vec<u64> {
    let frame = |p: Point3, z: Vec3| Frame::new(p, z, Vec3::X).unwrap();
    let level = |h: f64| frame(Point3::new(0.0, 0.0, h), Vec3::Z);
    let cylinder = |f: Frame, r: f64| {
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let (wide, top) = (10.0 * f64::from(n), 4.0 - 1e-4);
    let mut key = 1000;
    let mut ring = |asm: &mut Assembler<'_>, at: Frame, r: f64| {
        key += 2;
        let start = at.origin() + Vec3::X * r;
        let v = asm.add_vertex(key, start).unwrap();
        edge(asm, key + 1, circle(at, r), [v; 2])
    };
    let [low, high] = [-6.0, top].map(|h| ring(asm, level(h), wide));
    let (mut balls, mut entity) = (Vec::new(), 10);
    let mut bounds = vec![vec![(high, true)]];
    for i in 0..n * n {
        let [x, y] = [i % n, i / n].map(|k| 10.0 * f64::from(k) - 5.0 * f64::from(n - 1));
        let at = |h: f64| frame(Point3::new(x, y, h), Vec3::Z);
        let rim = ring(asm, at(4.0), 3.0);
        bounds.push(vec![(rim, false)]);
        entity += 2;
        if (i % n + i / n).is_multiple_of(2) {
            let sphere = Sphere::new(
                frame(Point3::new(x, y, 8.0), Vec3::Z),
                Length::from_mm(5.0),
                Sense::Forward,
            );
            let sphere = Surface::Sphere(sphere.unwrap());
            face(asm, entity, sphere, false, vec![vec![(rim, true)]]);
            balls.push(entity);
        } else {
            let foot = ring(asm, at(1.0), 3.0);
            // Right, the wall looks in and runs its upper rim about +z.
            let loops = vec![vec![(rim, false)], vec![(foot, true)]];
            face(asm, entity, cylinder(at(0.0), 3.0), true, loops);
            let floor = Surface::Plane(Plane::new(at(1.0)));
            face(asm, entity + 1, floor, true, vec![vec![(foot, true)]]);
        }
    }
    face(asm, 1, Surface::Plane(Plane::new(level(top))), true, bounds);
    let loops = vec![vec![(low, true)], vec![(high, false)]];
    face(asm, 2, cylinder(level(0.0), wide), true, loops);
    let floor = Plane::new(level(-6.0));
    face(
        asm,
        3,
        Surface::Plane(floor),
        false,
        vec![vec![(low, false)]],
    );
    balls
}

/// The balls of a drum with `n * n / 2` wrong walls all rest on every one of them. Kept for each ball
/// that was 4, 64 and 1,024 entries for 2, 8 and 32 of either.
#[test]
fn what_faces_told_together_rest_on_is_kept_once() {
    for (n, walls) in [(2, 2), (4, 8), (8, 32)] {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        let balls = mixed_drum(&mut asm, n);
        assert_eq!(balls.len(), walls);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work::new(&mut budget, &stop);
        let (reach, bands) = (asm.allowance(), BTreeMap::new());
        asm.neighbours = Neighbours::of(&asm.faces, &asm.spindles, reach, bands);
        asm.neighbours.trust = asm.standings(&mut work).unwrap();
        let told = asm.told_from_afar(&mut work).unwrap();
        assert_eq!(
            told.resting.faces(),
            walls,
            "{n}: balls that rest on a doubt"
        );
        assert_eq!(told.resting.kept(), walls, "{n}: doubts kept");
    }
}

/// The same drums read whole: each ball stays as written and is named once. The reading is charged
/// for all it walks: short of what it takes by any part it ends as exhausted, and it stops.
#[test]
fn a_drum_of_doubted_balls_names_each_once_and_is_charged() {
    let doc = Document::default();
    let read = |n: u32, limit: u64, stop: &Stop| {
        let mut asm = assembler(&doc);
        let balls = mixed_drum(&mut asm, n);
        let mut budget = Budget::new(limit);
        let mut work = Work::new(&mut budget, stop);
        let got = asm.read_neighbours(BTreeMap::new(), &mut work);
        let mut named = Vec::new();
        for note in &asm.notes {
            match note {
                Note::SideInDoubt { face, .. } => named.push(*face),
                other => panic!("{other:?}"),
            }
        }
        (got, balls, named, budget.used())
    };
    for n in [2, 4, 8] {
        let (got, balls, named, used) = read(n, u64::MAX, &Stop::new());
        got.unwrap();
        assert_eq!(named, balls, "{n}");
        for part in 0..16 {
            let (got, ..) = read(n, used * part / 16, &Stop::new());
            assert!(
                matches!(got, Err(BuildError::Exhausted(_))),
                "{n}, {part}: {got:?}"
            );
        }
        let (got, ..) = read(n, used - 1, &Stop::new());
        assert!(matches!(got, Err(BuildError::Exhausted(_))), "{n}: {got:?}");
        assert!(read(n, used, &Stop::new()).0.is_ok(), "{n}");
        let stop = Stop::new();
        stop.set();
        let (got, ..) = read(n, u64::MAX, &stop);
        assert!(matches!(got, Err(BuildError::Cancelled)), "{n}: {got:?}");
    }
}

/// What two faces of a void rest on together is for the shell's sign to bear out where either was
/// turned, and is asked for the first of them; a face that takes the opposite for granted has the
/// file refused.
#[test]
fn a_demand_shared_by_faces_keeps_its_sign_and_its_conflict() {
    let doc = Document::default();
    let taken = |turned: bool| Doubt {
        beside: 2,
        turned: Some(turned),
    };
    let borne = |role: ShellRole, turned: Option<usize>, other: Option<bool>| {
        let mut asm = assembler(&doc);
        mixed_drum(&mut asm, 2);
        asm.shells[0].role = role;
        asm.turned_rims.extend(turned);
        let mut resting = Resting::default();
        resting.run(vec![taken(false)], vec![0, 3]);
        if let Some(other) = other {
            resting.own(4, vec![taken(other)]);
        }
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = asm.bear(resting, &mut Work::new(&mut budget, &stop));
        let asked: Vec<usize> = asm.neighbours.premises().collect();
        let first = asm.neighbours.unsettled(|_| Some(true));
        got.map(|()| (asked, first))
    };
    for (role, turned, signed) in [
        (ShellRole::Void, None, false),
        (ShellRole::Void, Some(0), true),
        (ShellRole::Void, Some(3), true),
        (ShellRole::Outer, None, true),
    ] {
        let (asked, first) = borne(role, turned, Some(false)).unwrap();
        let want = if signed { vec![2] } else { Vec::new() };
        assert_eq!(asked, want, "{role:?}, {turned:?}");
        assert_eq!(first, signed.then_some((0, 2)), "{role:?}, {turned:?}");
    }
    let got = borne(ShellRole::Outer, None, Some(true));
    let refused = |e: &BuildError| {
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::Contradicted { beside: Some(_) },
                ..
            }
        )
    };
    assert!(got.as_ref().is_err_and(refused), "{got:?}");
}
