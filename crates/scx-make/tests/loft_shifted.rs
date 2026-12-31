// Written for solidcorex. Apache-2.0.
//! The pin's #33721 (solidcraft#33625): a loft moved whole is the same loft moved. The pin took its
//! skin's section parameters from homogeneous points about the origin, so a circle between two
//! squares gave another volume at another height. Here the sections are the pin's: a square of
//! half side 2 at z = 0, a circle of radius 2 in quarters at 10 and a square of half side 6 at
//! 16, moved by six shifts, plain and with both ends leaving (strengths 1.2 and 1).
//! Every result is a solid the Full check finds clean, and its volume and area may not change by
//! more than a relative 1e-9.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Leave, Loft, LoftEnd, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn section(at: [f64; 3], sides: Vec<Segment>) -> Section {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, sides)
}

/// The square's sides from its corner `(h, -h)`.
fn square(h: f64) -> Vec<Segment> {
    let p = [(h, -h), (h, h), (-h, h), (-h, -h)].map(|(x, y)| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn quarters(r: f64) -> Vec<Segment> {
    let p = [(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)].map(|(x, y)| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::arc(Point2::new(0.0, 0.0), p[i], p[(i + 1) % 4], Sense::Forward))
        .collect()
}

/// The volume and the area.
fn measures(b: &Brep) -> [f64; 2] {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut n, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    [
        volume(b, acc, &mut s, &mut n, &stop).unwrap().value,
        area(b, acc, &mut s, &mut n, &stop).unwrap().value,
    ]
}

#[test]
fn a_loft_moved_whole_keeps_its_volume_and_area() {
    let leave = |strength| {
        LoftEnd::Leave(Leave {
            angle: 0.0,
            strength,
        })
    };
    let mut failures = Vec::new();
    for (name, how) in [
        ("plain", Loft::new(LoftRules::as_saved())),
        (
            "leaving",
            Loft::new(LoftRules::as_saved()).with_ends(leave(1.2), leave(1.0)),
        ),
    ] {
        let mut base: Option<[f64; 2]> = None;
        for [x, y, z] in [
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 60.0],
            [0.0, 0.0, -8.0],
            [0.0, 0.0, -16.0],
            [0.0, 0.0, 1000.0],
            [500.0, -300.0, 1000.0],
        ] {
            let sections = [
                section([x, y, z], square(2.0)),
                section([x, y, z + 10.0], quarters(2.0)),
                section([x, y, z + 16.0], square(6.0)),
            ];
            let made = loft(
                &sections,
                &how,
                &mut PlainCx::new().cx(&Document::default()),
            );
            let body = match made {
                Ok(m) => m.body,
                Err(e) => {
                    failures.push(format!("{name} {x} {y} {z}: {e:?}"));
                    continue;
                }
            };
            let doc = Document::default();
            let report = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full);
            match report {
                Ok(r) if r.is_clean() && r.class == Class::Solid => {}
                r => {
                    let r: String = format!("{r:?}").chars().take(500).collect();
                    failures.push(format!("{name} {x} {y} {z}: {r}"));
                }
            }
            let got = measures(&body);
            if !got.iter().all(|m| m.is_finite() && *m > 0.0) {
                failures.push(format!("{name} {x} {y} {z}: measures {got:?}"));
                continue;
            }
            let want = *base.get_or_insert(got);
            if !(0..2).all(|i| (got[i] - want[i]).abs() <= 1e-9 * want[i]) {
                failures.push(format!("{name} {x} {y} {z}: {got:?} against {want:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
