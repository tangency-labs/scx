// Written for solidcorex. Apache-2.0.
//! [`face_contains_paid`]: all of it on the caller's budget and stop.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Mutex;

use scx_brep::Document;
use scx_num::frame::Frame;
use scx_testkit::bodies::uv_window;

use super::*;

/// The stops (by address) that are set once so many units are spent.
static STOPS: Mutex<BTreeMap<usize, u64>> = Mutex::new(BTreeMap::new());

fn key(stop: &Stop) -> usize {
    core::ptr::from_ref(stop).addr()
}

pub(super) fn sets_the_stop(stop: &Stop, used: u64) {
    let at = STOPS.lock().unwrap().get(&key(stop)).copied();
    if at.is_some_and(|at| used >= at) {
        stop.set();
    }
}

/// Where `uv` lies against `face`, and the units that look takes.
fn side(face: Face<'_>, uv: Point2) -> (Option<UvSide>, u64) {
    let mut units = 0;
    let Ok(got) = face.contains_uv_by(uv, |n| {
        units += n;
        Ok::<_, core::convert::Infallible>(())
    });
    (got, units)
}

/// A point a few roundings beside an upright side of a face on a cylinder: the foot placed nowhere is outside at
/// once, and the one placed in the face's box is another by a rounding, so near the side that the look takes
/// hundreds of units (row `PF11513`). The look at the foot's own uv is what is paid for, and it ends by the
/// budget and by the stop within itself.
#[test]
fn a_look_beside_the_boundary_is_paid_for_at_its_own_uv() {
    let doc = Document::default();
    let stop = Stop::new();
    let mut met = BTreeSet::new();
    let found = [0.5, 0.125, 1.0, 1.25].into_iter().find_map(|u0| {
        let (draft, id) = uv_window(u0).unwrap();
        let (body, _) = draft.finish(&doc).unwrap();
        let face = body.face(id).unwrap();
        let hit = (0..400).find_map(|k| {
            let p = (face.surface()).point(Point2::new(u0 - f64::from(k) * 1e-17, 0.371));
            let free = (face.surface())
                .invert(p, None, None, &mut Budget::unlimited(), &stop)
                .unwrap();
            let own = surface_foot(face, p, &mut Budget::unlimited(), &stop).unwrap();
            let (first, second) = (side(face, free.foot().at), side(face, own.0));
            met.insert(format!("{first:?} {second:?}"));
            let dear = first.0 == Some(UvSide::Outside) && second.1 > 50 * first.1;
            dear.then_some((p, first.1, second.1))
        });
        hit.map(|(p, cheap, dear)| (body, id, p, cheap, dear))
    });
    let (body, id, p, cheap, dear) = found.unwrap_or_else(|| panic!("{met:#?}"));
    let face = body.face(id).unwrap();

    let read = |limit: u64, at: u64| {
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        STOPS.lock().unwrap().insert(key(&stop), at);
        let got = face_contains_paid(&body, id, p, &mut budget, &stop);
        STOPS.lock().unwrap().remove(&key(&stop));
        (got, budget.used())
    };
    let mut region = Budget::unlimited();
    face.read_region_within(&mut region, &stop).unwrap();
    let before = region.used();
    let (got, whole) = read(u64::MAX, u64::MAX);
    let plain = face_contains(&body, id, p, &mut Budget::unlimited(), &stop);
    assert_eq!(got, plain);
    assert!(got.is_ok());
    assert!(whole > before + dear, "{whole}");
    assert_eq!(read(whole, u64::MAX).0, got);
    // what the first look and the region come to, twice, ends inside this look, as half of it does
    for limit in [
        0,
        before,
        2 * (before + cheap),
        before + dear / 2,
        whole - 1,
    ] {
        let (got, _) = read(limit, u64::MAX);
        assert_eq!(
            got,
            Err(BodyqError::Exhausted { limit }),
            "{limit} of {whole}"
        );
    }
    for at in [before + 2 * cheap, before + dear / 2] {
        let (got, used) = read(u64::MAX, at);
        assert_eq!(got, Err(BodyqError::Cancelled), "{at}");
        assert!(used < before + dear, "{used} at {at}");
    }
}

/// The paid answer is the free one, on the face, beside it and off it.
#[test]
fn a_paid_containment_is_the_free_one() {
    let doc = Document::default();
    let sides = [Length::from_mm(1.0); 3];
    let made = scx_testkit::bodies::made::block(&Frame::WORLD, sides, &doc).unwrap();
    let stop = Stop::new();
    let at = [-0.5, 0.0, 1e-9, 0.4, 1.0, 1.5];
    let mut on = 0;
    for f in made.body.faces() {
        for p in (0..216).map(|k| Point3::new(at[k % 6], at[k / 6 % 6], at[k / 36])) {
            let free = face_contains(&made.body, f.id(), p, &mut Budget::unlimited(), &stop);
            let paid = face_contains_paid(&made.body, f.id(), p, &mut Budget::unlimited(), &stop);
            assert_eq!(paid, free, "{p:?}");
            on += usize::from(paid.unwrap());
        }
    }
    assert!(on > 50, "{on}");
}
