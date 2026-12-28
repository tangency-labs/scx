// Written for solidcorex. Apache-2.0.
//! What a reading costs and when it is kept (row `PF10795`).
#![allow(clippy::unwrap_used)]

use super::*;
use core::f64::consts::PI;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

/// A tapered post and its bevel, the bevel's zero angle a quarter turn off its seam, each
/// cone's seam in `pieces`; the two bands, the wall first.
fn post(pieces: u32) -> (Brep, [FaceId; 2]) {
    let doc = Document::default();
    let q = Point2::new;
    let profile = [q(0., 0.), q(6., 0.), q(3., 15.), q(2., 16.), q(0., 16.)];
    let sides = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let mut plain = PlainCx::new();
    let body = scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let cone = |steep: bool| {
        let mut of = body.faces().filter(
            |f| matches!(f.surface(), Surface::Cone(c) if (c.half_angle().abs() > 0.5) == steep),
        );
        of.next().unwrap().id()
    };
    let bands = [cone(false), cone(true)];
    let mut draft = body.edit();
    let Surface::Cone(c) = body.face(bands[1]).unwrap().surface() else {
        unreachable!()
    };
    let frame = c.frame().turned(PI / 2.).unwrap();
    draft.face_mut(bands[1]).unwrap().surface =
        Cone::new(frame, c.radius(), c.half_angle(), c.sense())
            .unwrap()
            .into();
    draft.write_pcurves(bands[1], &doc).unwrap();
    for f in bands {
        let seam = body
            .edges()
            .find(|e| e.fins().len() == 2 && e.fins().all(|n| n.face == f))
            .unwrap();
        let EdgeShape::Curve { interval, .. } = seam.shape() else {
            unreachable!()
        };
        let mut rest = seam.id();
        for i in 1..pieces {
            let at = interval.min() + interval.length() * f64::from(i) / f64::from(pieces);
            rest = draft.split_edge(rest, at).unwrap().1;
        }
    }
    (draft.finish(&doc).map_err(|u| u.cause).unwrap().0, bands)
}

/// The two bands turned about y, the bevel by `more` than the wall.
fn turned(body: &Brep, bands: [FaceId; 2], more: f64) -> BTreeMap<FaceId, Surface> {
    let turn = |a| Affine::rotation(Point3::ORIGIN, Vec3::Y, a).unwrap();
    [(bands[0], turn(0.015)), (bands[1], turn(0.015 + more))]
        .into_iter()
        .map(|(f, map)| {
            let s = body.face(f).unwrap().surface().transformed(&map).unwrap().0;
            (f, s)
        })
        .collect()
}

/// A seam in many pieces asks many times and pays for one reading, a unit for each use of the
/// face and each fin of its rims at the most; a miss is kept as a hit is. A reading that runs
/// out or is stopped, however late, keeps nothing and is made whole the next time.
#[test]
fn a_split_seam_pays_for_one_reading_and_an_unfinished_one_is_not_kept() {
    const TOL: f64 = 1e-6;
    let mut paid = Vec::new();
    for pieces in [4_u32, 16, 64] {
        let (body, bands) = post(pieces);
        for (more, want) in [(0., true), (0.1, false)] {
            let new = turned(&body, bands, more);
            for f in bands {
                let uses = body.face(f).unwrap().uses().count() as u64;
                assert_eq!(uses, 2 * u64::from(pieces) + 2);
                let (mut pairs, mut budget) = (ConePairs::default(), Budget::unlimited());
                let go = Stop::new();
                for _ in 0..pieces {
                    let told = pairs.turned(&body, &new, f, TOL, (&mut budget, &go));
                    assert_eq!(told.unwrap(), want);
                }
                let whole = budget.used();
                if want {
                    assert!((2..=uses + 4).contains(&whole), "{whole} of {uses}");
                } else {
                    // every use, and both fins of both rims
                    assert_eq!(whole, uses + 4);
                }
                paid.push((pieces, want, f, whole));
                // every grant short of the whole, the last unit's too
                for grant in 0..whole {
                    let mut pairs = ConePairs::default();
                    let mut short = Budget::new(grant);
                    let e = pairs
                        .turned(&body, &new, f, TOL, (&mut short, &go))
                        .unwrap_err();
                    assert!(e.spent(), "{grant} of {whole}: {e:?}");
                    assert_ne!(e.kind(), ErrorKind::Defect);
                    assert!(pairs.0.is_empty());
                    let mut again = Budget::new(whole);
                    let told = pairs.turned(&body, &new, f, TOL, (&mut again, &go));
                    assert_eq!((told.unwrap(), again.used()), (want, whole));
                }
                let halted = Stop::new();
                halted.set();
                let mut stopped = ConePairs::default();
                let mut free = Budget::unlimited();
                let e = stopped.turned(&body, &new, f, TOL, (&mut free, &halted));
                assert!(matches!(e, Err(LocalError::Stopped)));
                assert!(stopped.0.is_empty() && free.used() == 0);
                // what is told already is told without a charge
                let told = pairs.turned(&body, &new, f, TOL, (&mut Budget::new(0), &go));
                assert_eq!(told.unwrap(), want);
            }
        }
    }
    // one of the two bands comes to the shared rim past a whole side of its seam
    assert!(
        paid.iter()
            .any(|&(n, hit, _, whole)| hit && n == 64 && whole > 64),
        "{paid:?}"
    );
}

/// A cone whose neighbour is not replaced, or is another cone after, has no pair.
#[test]
fn a_band_on_its_own_has_no_pair() {
    let (body, bands) = post(1);
    let ask = |new: &BTreeMap<FaceId, Surface>, f| {
        ConePairs::default()
            .turned(
                &body,
                new,
                f,
                1e-6,
                (&mut Budget::unlimited(), &Stop::new()),
            )
            .unwrap()
    };
    let both = turned(&body, bands, 0.);
    for (f, g) in [(bands[0], bands[1]), (bands[1], bands[0])] {
        assert!(ask(&both, f));
        let mut alone = both.clone();
        alone.remove(&g);
        assert!(!ask(&alone, f));
        let Some(Surface::Cone(c)) = both.get(&g) else {
            unreachable!()
        };
        let mut wider = both.clone();
        let r = scx_num::units::Length::from_mm(c.radius().mm() + 0.01);
        let other = Cone::new(*c.frame(), r, c.half_angle(), c.sense()).unwrap();
        wider.insert(g, other.into());
        assert!(!ask(&wider, f));
    }
}
