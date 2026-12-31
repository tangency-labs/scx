// Written for solidcorex. Apache-2.0.
//! A profile's wall of the resolution in the body made of it (row PF10945, review 1395X).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Findings, Scope};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The resolution.
const ZONE: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn full(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

/// A wall across the far axis is held to the numbers it is drawn in, and then to those of the body made of it: moved
/// back to the origin it is as thin and nothing there excuses it, so the maker names its two sides, and no body with a
/// finding is made (review 1395X).
#[test]
fn a_wall_far_out_is_a_body_only_where_its_place_excuses_it() {
    let doc = Document::default();
    let ring = |p: [[f64; 2]; 4]| -> Vec<Segment> {
        let q = p.map(|[x, y]| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect()
    };
    let (world, tip) = (Frame::WORLD, Vec3::new(0.36, -0.48, 0.8));
    let turned = Frame::new(Point3::ORIGIN, tip, Vec3::new(0.8, 0.6, 0.0)).unwrap();
    let mut bad = Vec::new();
    for k in [f64::from(1 << 24), f64::from(1 << 26)] {
        for h in [9.8e-6, 9.95e-6, ZONE, 1.01 * ZONE] {
            let outer = ring([[2.0, k], [12.0, k], [12.0, k + 10.0], [2.0, k + 10.0]]);
            let y = k + h;
            let hole = ring([[4.0, y], [9.0, y], [9.0, k + 4.0], [4.0, k + 4.0]]);
            let gap = y - k;
            let region = Region::new(outer, vec![hole], doc.resolution());
            let Ok(region) = region else {
                // thinner by more than the numbers there round by
                assert!(gap < ZONE - 1e-7, "{k} {h:e}: {gap:e}");
                continue;
            };
            assert_eq!(region.told_by_rounding() > 0, gap <= ZONE, "{k} {h:e}");
            for (name, frame) in [("world", world), ("turned", turned)] {
                let back = frame.origin() + frame.y().as_vec() * -k;
                let home = Frame::new(back, frame.z().as_vec(), frame.x().as_vec()).unwrap();
                for (at, frame, stood) in [("far", frame, true), ("home", home, gap > ZONE)] {
                    let mut cx = PlainCx::new();
                    let cx = &mut cx.cx(&doc);
                    let span = Span::new(Length::ZERO, mm(1.0));
                    let part = scx_make::Turn::Partial { from: 0.2, to: 0.9 };
                    let solids = [
                        scx_make::extrude(&region, &frame, span, cx).map(|m| m.body),
                        scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
                            .map(|m| m.body),
                        scx_make::revolve(&region, &frame, part, cx).map(|m| m.body),
                        scx_make::sheet(core::slice::from_ref(&region), &frame, cx).map(|m| m.body),
                        scx_make::prism(core::slice::from_ref(&region), &frame, span, cx)
                            .map(|m| m.body),
                    ];
                    for (i, made) in solids.into_iter().enumerate() {
                        let row = format!("{name} {at} {k} {h:e} #{i}");
                        let b = match made {
                            Ok(b) if stood => b,
                            Err(scx_make::MakeError::Refused(scx_make::Refusal::Profile(
                                scx_planar::PlanarError::Touching { a, b },
                            ))) if !stood => {
                                assert_ne!(a.in_loop, b.in_loop, "{row}");
                                continue;
                            }
                            other => {
                                bad.push(format!("{row}: {:?}", other.err()));
                                continue;
                            }
                        };
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let f = full(&b, proofs);
                            if !f.list.is_empty() || (i != 1 && i != 2 && !f.undecided.is_empty()) {
                                bad.push(format!(
                                    "{row} {proofs:?}: {:?} open {:?}",
                                    f.list, f.undecided
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} rows\n{}", bad.len(), bad.join("\n"));
}

/// A maker that carries the outline through more than planes and turns takes no wall that rounding alone holds apart,
/// wherever it stands, and names its two sides.
#[test]
fn a_maker_that_does_not_ask_takes_no_wall_told_by_rounding() {
    let doc = Document::default();
    let k = f64::from(1 << 26);
    let ring = |p: [[f64; 2]; 4]| -> Vec<Segment> {
        let q = p.map(|[x, y]| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect()
    };
    let y = k + ZONE;
    let outer = ring([[2.0, k], [5.0, k], [5.0, k + 10.0], [2.0, k + 10.0]]);
    let hole = ring([[3.0, y], [4.0, y], [4.0, k + 4.0], [3.0, k + 4.0]]);
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    // the hole's near side, and the two that end on it, against the outline's
    assert_eq!(region.told_by_rounding(), 3);
    let mut cx = PlainCx::new();
    let cx = &mut cx.cx(&doc);
    let from = Point3::ORIGIN;
    let line = scx_make::Piece::Line {
        from,
        to: Point3::new(0.0, 0.0, 5.0),
    };
    let path = scx_make::Path::new(&[line], doc.resolution()).unwrap();
    let plain = scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN);
    let round = scx_surface::Surface::Cylinder(
        scx_surface::Cylinder::new(Frame::WORLD, mm(10.0), scx_num::frame::Sense::Forward).unwrap(),
    );
    let bound = scx_make::Bound::Region(region.clone());
    let made = [
        scx_make::sweep(&region, &Frame::WORLD, &path, &plain, cx).map(|_| ()),
        scx_make::blended_revolve(&region, &region, &Frame::WORLD, 1.0, cx).map(|_| ()),
        scx_make::face(&round, &bound, cx).map(|_| ()),
    ];
    for (i, m) in made.into_iter().enumerate() {
        assert!(
            matches!(
                m,
                Err(scx_make::MakeError::Refused(scx_make::Refusal::Profile(
                    scx_planar::PlanarError::Touching { .. }
                )))
            ),
            "#{i}: {m:?}"
        );
    }
}

/// A plate with `n` holes in a row, each `h` over its near side, `k` out along y, and the frame that puts it back at
/// the origin.
fn row_of_holes(n: u32, k: f64, h: f64) -> (Region, Frame) {
    let ring = |[x0, x1]: [f64; 2], [y0, y1]: [f64; 2]| -> Vec<Segment> {
        let q = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect()
    };
    let holes = (0..n)
        .map(|i| {
            let x = 4.0 + 5.0 * f64::from(i);
            ring([x, x + 2.0], [k + h, k + 3.0])
        })
        .collect();
    let outer = ring([2.0, 12.0 + 5.0 * f64::from(n)], [k, k + 10.0]);
    let region = Region::new(outer, holes, Document::default().resolution()).unwrap();
    let home = Frame::new(Point3::new(0.0, -k, 0.0), Vec3::Z, Vec3::X).unwrap();
    (region, home)
}

type Maker = fn(&Region, &Frame, &mut Cx<'_>) -> Result<Brep, scx_make::MakeError>;

/// The makers that look at the outline in their own planes, with how many planes each looks in.
const MAKERS: [(&str, u64, Maker); 3] = [
    ("revolve", 33, |r, f, cx| {
        scx_make::revolve(r, f, scx_make::Turn::Full, cx).map(|m| m.body)
    }),
    ("extrude", 2, |r, f, cx| {
        scx_make::extrude(r, f, Span::new(Length::ZERO, mm(1.0)), cx).map(|m| m.body)
    }),
    ("sheet", 1, |r, f, cx| {
        scx_make::sheet(core::slice::from_ref(r), f, cx).map(|m| m.body)
    }),
];

/// The look at an outline in the maker's planes is on the caller's budget and stop: a maker already stopped looks at
/// nothing, one without a grant ends before the first corner, and what was gone through is reported where it refuses
/// and where it is cut short (review 1398M).
#[test]
fn the_look_in_the_makers_planes_is_paid_and_stopped() {
    let doc = Document::default();
    let k = f64::from(1 << 25);
    let run = |make: Maker, region: &Region, frame: &Frame, limit: u64, stopped: bool| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = make(region, frame, &mut cx);
        (made, scratch.charged())
    };
    for n in [1, 32, 256] {
        let (region, home) = row_of_holes(n, k, 9.997e-6);
        assert_eq!(region.told_by_rounding(), 3 * n as usize);
        let corners = 4 + 4 * u64::from(n);
        for (name, planes, make) in MAKERS {
            let row = format!("{name} {n}");
            for limit in [0, u64::MAX] {
                let (made, charged) = run(make, &region, &home, limit, true);
                assert!(
                    matches!(made, Err(scx_make::MakeError::Stopped(_))),
                    "{row}: {:?}",
                    made.err()
                );
                assert_eq!(charged, 0, "{row}");
            }
            // every corner in every plane, and the first pair is one place in the first
            let look = corners * planes + 1;
            let (made, charged) = run(make, &region, &home, look, false);
            assert!(
                matches!(
                    made,
                    Err(scx_make::MakeError::Refused(scx_make::Refusal::Profile(
                        scx_planar::PlanarError::Touching { .. }
                    )))
                ),
                "{row}: {:?}",
                made.err()
            );
            assert_eq!(charged, look, "{row}");
            for limit in [0, planes, look / 2, look - 1] {
                let (made, charged) = run(make, &region, &home, limit, false);
                let kind = made.map(|_| ()).map_err(|e| e.kind());
                assert_eq!(
                    kind,
                    Err(scx_num::error::ErrorKind::Exhausted),
                    "{row} {limit}"
                );
                // the unit that was not granted is on record, as everywhere, and nothing past it
                assert_eq!(charged, limit + 1, "{row}");
            }
        }
    }
    // clear of the resolution there is nothing to look at, however many holes, and the bodies are made
    let (region, home) = row_of_holes(256, k, 1.01 * ZONE);
    assert_eq!(region.told_by_rounding(), 0);
    let (far, _) = row_of_holes(256, k, 9.997e-6);
    for (name, planes, make) in MAKERS {
        let (made, clear) = run(make, &region, &home, u64::MAX, false);
        assert!(made.is_ok(), "{name}: {:?}", made.err());
        // where it is drawn the wall stands, and the maker goes on past the whole look
        let (made, stood) = run(make, &far, &Frame::WORLD, u64::MAX, false);
        assert!(made.is_ok(), "{name}: {:?}", made.err());
        assert_eq!(stood - clear, (4 + 4 * 256 + 3 * 256) * planes, "{name}");
    }
}

/// Several profiles in one call are looked at on one grant: the sum over all of them is what it takes and what is
/// reported, and one unit less ends in the last one (review 1400G).
#[test]
fn a_list_of_profiles_is_looked_at_on_one_grant() {
    type Many = fn(&[Region], &mut Cx<'_>) -> Result<Brep, scx_make::MakeError>;
    let makers: [(&str, u64, Many); 2] = [
        ("sheet", 11, |r, cx| {
            scx_make::sheet(r, &Frame::WORLD, cx).map(|m| m.body)
        }),
        ("prism", 22, |r, cx| {
            let span = Span::new(Length::ZERO, mm(1.0));
            scx_make::prism(r, &Frame::WORLD, span, cx).map(|m| m.body)
        }),
    ];
    let doc = Document::default();
    let run = |make: Many, regions: &[Region], limit: u64, stopped: bool| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = make(regions, &mut cx).map(|_| ()).map_err(|e| e.kind());
        (made, scratch.charged())
    };
    let row = |n: u32, h: f64| -> Vec<Region> {
        (0..n)
            .map(|i| row_of_holes(1, f64::from((1 << 25) + 32 * i), h).0)
            .collect()
    };
    for (name, each, make) in makers {
        for n in [1, 2, 8] {
            let (regions, whole) = (row(n, 9.997e-6), each * u64::from(n));
            let at = format!("{name} {n}");
            for limit in [whole, u64::MAX] {
                assert_eq!(run(make, &regions, limit, false), (Ok(()), whole), "{at}");
            }
            // one short, and what the first profile alone takes less one: the unit not granted is on record
            for limit in [whole - 1, each - 1] {
                let short = Err(scx_num::error::ErrorKind::Exhausted);
                assert_eq!(
                    run(make, &regions, limit, false),
                    (short, limit + 1),
                    "{at}"
                );
            }
            let stopped = Err(scx_num::error::ErrorKind::Cancelled);
            assert_eq!(run(make, &regions, whole, true), (stopped, 0), "{at}");
            // clear of the resolution nothing is asked for
            assert_eq!(
                run(make, &row(n, 1.01 * ZONE), 0, false),
                (Ok(()), 0),
                "{at}"
            );
        }
    }
    // moved home, the farther profile still stands far out and the nearer does not: the work on both is on record
    let farther = row_of_holes(1, f64::from(1 << 26), 9.997e-6).0;
    let (far, home) = row_of_holes(1, f64::from(1 << 25), 9.997e-6);
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = scx_make::sheet(&[farther, far], &home, &mut cx);
    assert!(
        matches!(made, Err(scx_make::MakeError::Refused(_))),
        "{:?}",
        made.err()
    );
    // the first's eight corners and three pairs, the second's eight corners and its first pair
    assert_eq!(scratch.charged(), 11 + 9);
}
