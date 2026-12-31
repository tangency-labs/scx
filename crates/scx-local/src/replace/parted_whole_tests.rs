// Written for solidcorex. Apache-2.0.
//! Row `PF12548`: the work of the look for a face in lobes ([`crate::crevice::lobes_at`]) before a body's
//! touches part, and what [`parted_whole`] books of it on each way out.

#![allow(clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeUse, EntityKind, LoopRecord};
use scx_num::error::ErrorKind;
use scx_surface::{Cylinder, Plane};

use super::*;
use crate::crevice::lobes_at;

type New = BTreeMap<FaceId, Surface>;

const LONG: u32 = 3000;

/// What is asked for the round walls of [`bosses`].
#[derive(Clone, Copy, PartialEq)]
enum Ask {
    /// Both a millimetre in, which parts the touch.
    Walls,
    /// The plate's bottom two millimetres down, clear of the touch.
    Bottom,
}

/// A plate with two bosses of radius 6 that touch along one edge of four walls, their tops one face where
/// `one`; [`LONG`] ids of faces that are gone among its own; and the new surfaces of `ask`.
fn bosses(one: bool, ask: Ask) -> (Brep, New) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = |x: f64, y: f64| Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let size = [mm(40.0), mm(30.0), mm(5.0)];
    let mut body = scx_make::block(&at(-20.0, -15.0), size, cx).unwrap().body;
    for x in [-6.0, 6.000_01] {
        let boss = scx_make::cylinder(&at(x, 0.0), mm(6.0), mm(12.0), cx).unwrap();
        body = boolean(&body, &boss.body, BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    assert!(body.edges().any(|e| e.fins().len() == 4));
    let mut draft = body.edit();
    draft.skip(EntityKind::Face, LONG).unwrap();
    if one {
        let tops: Vec<FaceId> = (body.faces())
            .filter(|f| f.uses().all(|u| u.start().point().z > 11.0))
            .map(Face::id)
            .collect();
        let [f, g] = tops[..] else { panic!("{tops:?}") };
        let starts = |f: FaceId| -> Vec<VertexId> {
            (body.face(f).unwrap().uses())
                .map(|u| u.start().id())
                .collect()
        };
        let (p, q) = (starts(f), starts(g));
        let v = *p.iter().find(|v| q.contains(v)).unwrap();
        let gone = draft.merge_face(g, f).unwrap();
        let from = |uses: &[EdgeUse], at: &[VertexId]| {
            let mut uses = uses.to_vec();
            uses.rotate_left(at.iter().position(|w| *w == v).unwrap());
            uses
        };
        draft
            .edit_face(f, |r| {
                let mut uses = from(&r.loops.first().unwrap().uses, &p);
                uses.extend(from(&gone.loops.first().unwrap().uses, &q));
                r.loops = vec![LoopRecord::new(uses)];
            })
            .unwrap();
        draft.write_pcurves(f, &doc).unwrap();
    }
    let body = draft.finish(&doc).unwrap().0;
    assert!(body.face_slots() > LONG as usize);
    let new = (body.faces())
        .filter_map(|f| match (ask, f.surface()) {
            (Ask::Walls, Surface::Cylinder(c)) => {
                let less = Cylinder::new(*c.frame(), mm(c.radius().mm() - 1.0), c.sense()).unwrap();
                Some((f.id(), Surface::Cylinder(less)))
            }
            (Ask::Bottom, Surface::Plane(_))
                if f.uses().all(|u| u.start().point().z.abs() < 1e-9) =>
            {
                let down = Frame::new(Point3::new(0.0, 0.0, -2.0), -Vec3::Z, Vec3::X).unwrap();
                Some((f.id(), Surface::Plane(Plane::new(down))))
            }
            _ => None,
        })
        .collect();
    (body, new)
}

/// The look alone: whether it found a face in lobes, and its work.
fn look(body: &Brep, new: &New, grant: u64, stop: &Stop) -> (Result<bool, LocalError>, u64) {
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let cx = &Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let budget = &mut Budget::new(grant);
    let found = lobes_at(body, new, cx, budget).map(|o| o.is_some());
    (found, budget.used())
}

/// The look pays for the ids of faces that are gone only where a moved face touches, and there whether or
/// not a face is in lobes; every grant short of its work is the budget's answer.
#[test]
fn a_look_that_finds_no_face_in_lobes_is_paid() {
    for (one, ask, found) in [
        (true, Ask::Walls, true),
        (false, Ask::Walls, false),
        (true, Ask::Bottom, false),
    ] {
        let (body, new) = bosses(one, ask);
        assert_eq!(new.len(), if ask == Ask::Walls { 2 } else { 1 });
        let (told, all) = look(&body, &new, u64::MAX, &Stop::new());
        assert_eq!(told, Ok(found));
        let fins: usize = body
            .edges()
            .map(|e| e.fins().len())
            .filter(|&n| n > 2)
            .sum();
        let least = body.edge_slots() + fins;
        if ask == Ask::Walls {
            let uses: usize = body.faces().map(|f| f.uses().count()).sum();
            assert!(all >= (least + body.face_slots() + uses) as u64, "{all}");
        } else {
            assert_eq!(all, least as u64);
        }
        assert_eq!(look(&body, &new, all, &Stop::new()), (Ok(found), all));
        let step = usize::try_from(all / 97).unwrap() | 1;
        for grant in (0..all).step_by(step).chain([all - 1]) {
            let (short, _) = look(&body, &new, grant, &Stop::new());
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = look(&body, &new, u64::MAX, &stop).0;
        assert_eq!(stopped, Err(LocalError::Stopped));
    }
}

/// The look's work is booked once whatever comes of it: where the pieces are found, where there are none
/// and the touch parts, where nothing parts and the rerun is declined, and where the grant runs out.
#[test]
fn the_look_is_booked_on_every_way_out() {
    let run = |body: &Brep, new: &New, grant: u64| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let with: Vec<_> = new.clone().into_iter().collect();
        let made = parted_whole(body, &with, new.clone(), &mut Known::default(), cx);
        (made.map(|m| m.is_some()), scratch.charged())
    };
    let part = |body: &Brep, new: &New| {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = crate::part::part(body, new, None, cx).map(|p| p.is_some());
        (made, scratch.charged())
    };
    for (one, ask, parts) in [
        (true, Ask::Walls, true),
        (false, Ask::Walls, true),
        (true, Ask::Bottom, false),
    ] {
        let (body, new) = bosses(one, ask);
        let (found, looked) = look(&body, &new, u64::MAX, &Stop::new());
        let (made, booked) = run(&body, &new, u64::MAX);
        assert_eq!(made.unwrap(), parts);
        assert!(booked > looked, "{booked} for {looked}");
        if found == Ok(false) {
            let (parted, apart) = part(&body, &new);
            assert_eq!(parted, Ok(parts));
            assert!(
                booked >= looked + apart,
                "{booked} for {looked} and {apart}"
            );
            if !parts {
                assert_eq!(booked, looked + apart);
            }
        }
        let (short, booked) = run(&body, &new, looked - 1);
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
        let spent = look(&body, &new, looked - 1, &Stop::new()).1;
        assert_eq!(booked, spent, "booked once, as spent");
    }
}
