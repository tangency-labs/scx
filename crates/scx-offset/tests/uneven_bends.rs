// Written for solidcorex. Apache-2.0.
//! `thicken` where one wall of a bend ends and the other goes on (`uneven_bend.rs`, scx#3623): which
//! rims run on, the corner at a slanted foot, spline copies, and what the sheet's own record says. Every
//! volume is by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EntityKind};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::fmath::tan;
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_planar::Region;

use crate::sc_b11::{frame, mm, polygon, vol, with_cx};
use crate::thicken_shared_edge::{BOTH, both, granted, made, nameless, stitched};
use crate::thicken_walls_on_a_line::{P, cornered, cut_wall, none, one_sided, wrong};
use crate::touching_hollows::splined;

/// A wall at `deg`, `long` off the line, from `foot` at its far end (0 at the line) up to `high`.
fn wall(deg: f64, long: f64, [foot, high]: P) -> Brep {
    let outline = [[0.0, 0.0], [long, foot], [long, high], [0.0, high]];
    cut_wall(deg, &outline, vec![])
}

/// Every volume and side of `sheet` by 1 in all, inside the bend, outside and half each way, given in that
/// order.
fn held(name: &str, sheet: &Brep, [inside, outside, half]: [f64; 3]) -> Vec<String> {
    let mut found = wrong(name, sheet, both(0.5), half, 1);
    found.extend(one_sided(name, sheet, [inside, outside]));
    found
}

/// A foot that rises 1 in 5 from the line, the lower wall's, the other's or both, under a higher wall and
/// under one as high. Each wall goes as far as the mitre there, `c` times as far off as the layer is, `c` the
/// cotangent of half the angle: so the layer `u` inside the sheet lacks `6 c u` of each wall and has
/// `(c u)^2 / 10` under each such foot back, and the whole is the sum of the layers.
#[test]
fn a_slanted_foot_is_open_as_far_as_the_mitre() {
    let mut found = Vec::new();
    for (deg, c) in [(90.0, 1.0), (60.0, 3f64.sqrt()), (120.0, 1.0 / 3f64.sqrt())] {
        for (high, feet) in [
            (6.0, [0.0, 1.0]),
            (10.0, [0.0, 1.0]),
            (10.0, [1.0, 0.0]),
            (10.0, [1.0, 1.0]),
        ] {
            let flat = (high * 20.0 - feet[0] * 40.0) + (6.0 * 15.0 - feet[1] * 22.5);
            let under = (feet[0] + feet[1]) * c * c;
            let wants = [
                flat - 6.0 * c + under / 30.0,
                flat + 6.0 * c + under / 30.0,
                flat + under / 120.0,
            ];
            let one = wall(0.0, 20.0, [feet[0] * 4.0, high]);
            let other = wall(deg, 15.0, [feet[1] * 3.0, 6.0]);
            for (name, two) in [
                ("one first", [one.clone(), other.clone()]),
                ("other first", [other, one]),
            ] {
                let name = format!("{deg} {high} {feet:?} {name}");
                found.extend(held(&name, &stitched(&two), wants));
            }
        }
    }
    none(&found);
}

/// The rim of the higher wall leans off the line by `off` over the 4 it goes on, half a degree or less. Nearer
/// than the resolution it runs on. Exactly that and more it leans, and is the ordinary thicken's.
#[test]
fn a_rim_runs_on_where_it_stays_nearer_to_the_line_than_the_resolution() {
    let mut found = Vec::new();
    for off in [0.0, 1e-9, 0.9e-5, -0.9e-5] {
        let outline = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [off, 10.0],
            [0.0, 6.0],
        ];
        let two = [
            cut_wall(0.0, &outline, vec![]),
            wall(90.0, 15.0, [0.0, 6.0]),
        ];
        let less = 2.0 * off;
        let wants = [284.0, 296.0, 290.0].map(|v| v - less);
        found.extend(held(&format!("{off}"), &stitched(&two), wants));
    }
    none(&found);
    for off in [1.1e-5, -1.1e-5, 1e-3, -1e-3] {
        let outline = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [off, 10.0],
            [0.0, 6.0],
        ];
        let two = [
            cut_wall(0.0, &outline, vec![]),
            wall(90.0, 15.0, [0.0, 6.0]),
        ];
        for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0)), both(0.5)] {
            for proofs in BOTH {
                // its wall crosses the bend's line far off, further than the lower wall goes
                let said = made(&stitched(&two), how, proofs).map(|m| vol(&m.body));
                let refused = matches!(said, Err(OffsetError::Unsupported(_)));
                assert!(refused, "{off} {how:?}: {said:?}");
            }
        }
    }
}

/// Flat walls and spline copies of them, one or both, with the same volume and as many faces.
#[test]
fn spline_copies_of_the_walls_get_the_flat_ones_answer() {
    let (high, low) = (wall(0.0, 20.0, [0.0, 10.0]), wall(90.0, 15.0, [0.0, 6.0]));
    let mut found = Vec::new();
    let mut faces = Vec::new();
    for (name, a, b) in [
        ("flat", high.clone(), low.clone()),
        ("high", splined(&high), low.clone()),
        ("low", high.clone(), splined(&low)),
        ("both", splined(&high), splined(&low)),
    ] {
        let sheet = stitched(&[a, b]);
        found.extend(held(name, &sheet, [284.0, 296.0, 290.0]));
        for proofs in BOTH {
            if let Ok(done) = made(&sheet, both(0.5), proofs) {
                faces.push(done.body.faces().len());
            }
        }
    }
    none(&found);
    assert!(faces.iter().all(|&n| n == faces[0]), "{faces:?}");
}

/// Every face of the body names a face or an edge of the sheet, and what the sheet's record says of the whole
/// is said of the body.
#[test]
fn the_body_keeps_the_sheets_names_and_its_record() {
    let sheet = stitched(&[wall(0.0, 20.0, [0.0, 10.0]), wall(90.0, 15.0, [0.0, 6.0])]);
    let owes = Basis::Sampled {
        owed: Owed::LegacyPole,
    };
    let sheet = with_cx(|cx| {
        let mut d = sheet.edit();
        d.note(owes);
        d.finish(cx.doc).unwrap().0
    });
    assert!(sheet.noted().contains(&owes));
    for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0)), both(0.5)] {
        for proofs in BOTH {
            let done = made(&sheet, how, proofs).unwrap();
            assert_eq!(nameless(&sheet, &done), vec![], "{how:?}");
            assert!(done.body.noted().contains(&owes), "{how:?}");
        }
    }
}

/// `sheet` thickened with the stop set before.
fn stopped(sheet: &Brep, how: Thicken) -> Result<Done<scx_offset::Thickened>, OffsetError> {
    let (doc, settings) = (
        Document::default(),
        Settings::new().with_proofs(Proofs::Prove),
    );
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx)
}

/// The least grant that builds gives the same body, one unit less ends as a spent budget, and a set stop as
/// a stop.
pub fn ends_by_name(sheet: &Brep, how: Thicken) {
    let (whole, told) = granted(sheet, how, u64::MAX);
    let whole = vol(&whole.unwrap().body);
    let (mut short, mut enough) = (0, 64 * told);
    while enough - short > 1 {
        let grant = short.midpoint(enough);
        match granted(sheet, how, grant).0 {
            Ok(done) => {
                assert!((vol(&done.body) - whole).abs() < 1e-9, "{grant}");
                enough = grant;
            }
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
                short = grant;
            }
        }
    }
    assert!(granted(sheet, how, enough).1 <= enough, "{enough}");
    let ended = stopped(sheet, how).unwrap_err();
    assert_eq!(ended.kind(), ErrorKind::Cancelled, "{ended:?}");
}

#[test]
fn a_grant_one_short_and_a_stop_end_by_name() {
    let sheet = stitched(&[wall(0.0, 20.0, [0.0, 10.0]), wall(60.0, 15.0, [3.0, 6.0])]);
    ends_by_name(&sheet, both(1.0));
}

/// Outside a sharp bend of 60 degrees no square end comes into the corner, so a falling top and a slanted foot
/// are built there. The layer `u` outside goes `c u` past the line, `c` the root of 3, along the lines of the
/// top and the foot; the higher wall's is cut like the lower one's.
#[test]
fn outside_a_sharp_bend_slants_are_built() {
    let c = 3f64.sqrt();
    let outline = |foot: f64| [[0.0, 0.0], [15.0, foot * 15.0], [15.0, 4.5], [0.0, 6.0]];
    for foot in [0.0, 0.2] {
        let two = [
            wall(0.0, 20.0, [0.0, 10.0]),
            cut_wall(60.0, &outline(foot), vec![]),
        ];
        let sheet = stitched(&two);
        // each wall's part past the line at `s` is 6 + s / 10 high, and the lower one's foot falls by `foot s`
        let past = |k: f64| 6.0 * c / 2.0 + k * c * c / 6.0;
        let low = 15.0 * 5.25 - foot * 112.5;
        let right = 200.0 + low + past(0.1) + past(0.1 + foot);
        let built: Vec<Vec<String>> = [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))]
            .map(|how| wrong(&format!("{foot}"), &sheet, how, right, 1))
            .into();
        assert!(built.iter().any(Vec::is_empty), "{built:#?}");
    }
}

/// A middle wall higher than both its neighbours, at 60 degrees to each, which stand on one side of it or on
/// both: each bend has its own strip left out, the one 4 high and the other 6.
#[test]
fn a_wall_between_two_uneven_bends_lacks_both_strips() {
    let c = 3f64.sqrt();
    let mut found = Vec::new();
    for (side, [low, next]) in [
        (1.0, [4.0, 6.0]),
        (1.0, [6.0, 4.0]),
        (-1.0, [4.0, 6.0]),
        (-1.0, [6.0, 4.0]),
    ] {
        // the far one leans back over the middle one, from its end at 12
        let far = with_cx(|cx| {
            let outline = polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, next], [0.0, next]]);
            let r = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
            let (x, y) = (-0.5, side * c / 2.0);
            let on = frame([12.0, 0.0, 0.0], [y, -x, 0.0], [x, y, 0.0]);
            scx_make::sheet(&[r], &on, cx).unwrap().body
        });
        let walls = [
            wall(0.0, 12.0, [0.0, 10.0]),
            wall(60.0, 5.0, [0.0, low]),
            far,
        ];
        let flat = 120.0 + 5.0 * (low + next);
        // a mitre takes `c` times its height inside its bend and adds it outside
        let off = c * (low + side * next);
        for order in [[0, 1, 2], [2, 1, 0], [1, 0, 2]] {
            let sheet = stitched(&order.map(|i| walls[i].clone()));
            let name = format!("{side} {low} {next} {order:?}");
            found.extend(held(&name, &sheet, [flat - off, flat + off, flat]));
        }
    }
    none(&found);
}

/// By 1 to one side, near a right angle. A little under it the square end of one wall comes through the other,
/// by the angle's cosine: here less than the resolution, as much and more. Under a level top the strip is left
/// out. Under one that rises by 1 in 10 it can't be: more than the resolution is refused there, and less has
/// the volume of the mitre all the same.
#[test]
fn a_bend_a_hair_from_a_right_angle_is_built() {
    let mut found = Vec::new();
    for less in [-1.1e-5, -1e-9, 0.0, 1e-12, 0.9e-5, 1e-5, 1.1e-5, 1e-3] {
        let deg = 90.0 - f64::to_degrees(less);
        // the cotangent of half the angle
        let c = 1.0 / tan(f64::to_radians(deg) / 2.0);
        for rise in [0.0, 0.1] {
            let outline = [
                [0.0, 0.0],
                [15.0, 0.0],
                [15.0, 6.0 + 15.0 * rise],
                [0.0, 6.0],
            ];
            let two = [
                wall(0.0, 20.0, [0.0, 10.0]),
                cut_wall(deg, &outline, vec![]),
            ];
            let sheet = stitched(&two);
            let flat = 200.0 + 90.0 + 112.5 * rise;
            // each wall runs on to the mitre, `c u` past the line in the layer `u`, under the falling line of
            // the top there
            let outside = flat + 6.0 * c - rise * c * c / 3.0;
            // inside, the higher wall has the whole corner up to its mitre, a kite of area `c` whose middle is
            // `c / 2` along the lower wall
            let shared = c * (6.0 + rise * c / 2.0);
            let name = format!("{less} {rise}");
            let off = one_sided(&name, &sheet, [flat - shared, outside]);
            if rise > 0.0 && less > 1.05e-5 {
                assert!(!off.is_empty(), "{name}");
                let ways = [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))];
                let refused = ways.iter().filter(|&&how| cornered(&sheet, how)).count();
                assert_eq!(refused, 1, "{name}: {off:#?}");
            } else if less.to_bits() != 1e-5_f64.to_bits() || rise == 0.0 {
                found.extend(off);
            }
        }
    }
    none(&found);
}

/// `sheet` with `gap` freed vertices behind its own.
fn gapped(sheet: &Brep, gap: u32) -> Brep {
    let mut draft = sheet.edit();
    draft.skip(EntityKind::Vertex, gap).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// What a thicken reports buys it again, for a flat sheet and for one taken apart at an uneven bend, and with
/// an even bend too the report has all that the search for uneven bends was charged, once: freed vertices
/// behind the sheet's own add as much to the report as to the charge.
#[test]
fn the_report_has_the_search_for_uneven_bends_once() {
    let wall_90 = wall(90.0, 15.0, [0.0, 6.0]);
    let even = [wall(0.0, 20.0, [0.0, 6.0]), wall_90.clone()];
    let uneven = [wall(0.0, 20.0, [0.0, 10.0]), wall_90];
    let sheets = [
        ("flat", wall(0.0, 20.0, [0.0, 10.0])),
        ("even", stitched(&even)),
        ("uneven", stitched(&uneven)),
    ];
    for (name, sheet) in sheets {
        for how in [Thicken::In(mm(1.0)), Thicken::Out(mm(1.0)), both(0.5)] {
            let mut first = None;
            for gap in [0_u32, 4096, 65_536] {
                let sheet = gapped(&sheet, gap);
                let (done, told) = granted(&sheet, how, u64::MAX);
                let work = done.unwrap().report.work;
                let (work_0, told_0) = *first.get_or_insert((work, told));
                let name = format!("{name} {gap} {how:?}");
                assert_eq!(work - work_0, told - told_0, "{name}");
                // a unit for 16 slots, more where the parts are copied with theirs
                assert!(told - told_0 >= u64::from(gap / 16), "{name}");
                // what a bend's check for faces that cross takes was never in the report
                if !name.starts_with("even") {
                    let again = granted(&sheet, how, work).0;
                    assert!(again.is_ok(), "{name}: {work} {:?}", again.err());
                }
                // the charge of the sheet thickened as it is buys it, and one less does not
                if !name.starts_with("uneven") {
                    assert!(granted(&sheet, how, told).0.is_ok(), "{name}: {told}");
                    let short = granted(&sheet, how, told - 1).0.unwrap_err();
                    assert_eq!(short.kind(), ErrorKind::Exhausted, "{name}: {short:?}");
                }
            }
        }
    }
}

/// A rim of the higher wall that leans off the line by more than the resolution is the ordinary thicken's.
/// With the rim `d` in at the top, 4 above the lower wall, each wall loses `c u` of its length over the lower
/// 6 in the layer `u` inside, `c` the cotangent of half the angle, and the rim starts where it meets the
/// corner moved by that, `4 c u / d` higher: `290 - 2 d - 12 c u - 2 (c u)^2 / d` in all.
#[test]
fn a_leaning_rim_starts_where_it_meets_the_moved_corner() {
    let volume = |d: f64, c: f64, [from, to]: [f64; 2]| {
        let up_to =
            |u: f64| (290.0 - 2.0 * d) * u - 6.0 * c * u * u - 2.0 * c * c * u * u * u / (3.0 * d);
        up_to(to) - up_to(from)
    };
    assert!((volume(0.1, 1.0, [0.0, 0.01]) - 2.897_393_333_333_333).abs() < 1e-12);
    let mut found = Vec::new();
    for (deg, c) in [(60.0, 3f64.sqrt()), (90.0, 1.0), (120.0, 1.0 / 3f64.sqrt())] {
        for d in [0.1, -0.1, 1.0, -1.0] {
            let outline = [[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [d, 10.0], [0.0, 6.0]];
            let two = [cut_wall(0.0, &outline, vec![]), wall(deg, 15.0, [0.0, 6.0])];
            let sheet = stitched(&two);
            for t in [0.001, 0.01, 0.1, 1.0] {
                // `In` is inside this bend
                for (how, layers) in [
                    (Thicken::In(mm(t)), [0.0, t]),
                    (Thicken::Out(mm(t)), [-t, 0.0]),
                    (both(t / 2.0), [-t / 2.0, t / 2.0]),
                ] {
                    let name = format!("{deg} {d} {how:?}");
                    match made(&sheet, how, Proofs::Prove) {
                        Ok(m) => {
                            let (got, want) = (vol(&m.body), volume(d, c, layers));
                            if (got - want).abs() > 1e-10 {
                                found.push(format!("{name}: {got} for {want}"));
                            }
                        }
                        // thick walls, and a rim that leans out with any wall inside, are refused
                        Err(OffsetError::Unsupported(_))
                            if t > 0.05 || (d < 0.0 && layers[1] > 0.0) => {}
                        Err(e) => found.push(format!("{name}: {e:?}")),
                    }
                }
            }
        }
    }
    none(&found);
}
