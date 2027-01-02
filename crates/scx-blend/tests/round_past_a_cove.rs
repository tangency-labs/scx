// Written for solidcorex. Apache-2.0.
//! A round along a wall's side that ends on a slanted face just past a cove (#4948). Its foot leaves the cove for the
//! upright front before the slanted face cuts it off: from the smooth edge on the ball rolls on the upright, not on
//! the cove's cylinder carried on.
//!
//! **Truth.** What the ball leaves of each slice parallel to the front, integrated outside any kernel. At the
//! depth d under the front the round of radius r takes the last r - sqrt(r² - (r - d)²) before the side, and the slice is
//! the leaning front, the cove of radius R + d and the upright, cut by the slant.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use scx_blend::{BlendAsk, InsertError, RollWhy, Size, blend};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{arc, common, edges_at, extrude_in, frame, mm, polygon, round, sound, vol};

/// Where the cove goes over into the upright front at y = 20.5.
const TOP: f64 = 32.5;

/// A wall whose front leans in by 5 in 12 from z = 6, goes through a cove of radius `cove` and stands upright from
/// [`TOP`] on. Its side is x = 15 up to z = 31, then runs along x + z = 46 to x = 10. `turned` has its front the
/// other way, by half a turn.
fn wall(cove: f64, turned: bool) -> Brep {
    let axis = 20.5 - cove;
    let low = -fmath::atan2(5.0, 12.0);
    let start = [axis + cove * fmath::cos(low), TOP + cove * fmath::sin(low)];
    let foot = start[0] - (start[1] - 6.0) * 5.0 / 12.0;
    let mut front = polygon(&[
        [foot, 6.0],
        [44.0, 6.0],
        [44.0, 56.0],
        [20.5, 56.0],
        [20.5, TOP],
        start,
    ]);
    front.splice(4..5, [arc([axis, TOP], cove, 0.0, low)]);
    let way = if turned { -1.0 } else { 1.0 };
    let across = frame([0.0; 3], [way, 0.0, 0.0], [0.0, way, 0.0]);
    let front = extrude_in(&across, front, vec![], -20.0, 20.0);
    let back = frame([0.0; 3], [0.0, -way, 0.0], [way, 0.0, 0.0]);
    let outline = polygon(&[
        [-15.0, 6.0],
        [15.0, 6.0],
        [15.0, 31.0],
        [10.0, 36.0],
        [10.0, 56.0],
        [-15.0, 56.0],
    ]);
    common(&front, &extrude_in(&back, outline, vec![], -60.0, 0.0))
}

/// The front's y at `z`.
fn front(cove: f64, z: f64) -> f64 {
    let axis = 20.5 - cove;
    let start = TOP - cove * 5.0 / 13.0;
    if z > start {
        axis + (cove * cove - (z - TOP) * (z - TOP)).sqrt()
    } else {
        axis + cove * 12.0 / 13.0 - (start - z) * 5.0 / 12.0
    }
}

/// Where a slanted face cuts the sheet of both supports, its cut lies on that face, not on the bottom under it.
///
/// The wall's side edges up to the slanted face rounded, for coves and radii on both sides of the one (1.5) from which
/// the foot crosses onto the upright: what each takes off is the integral's.
#[test]
fn a_round_past_a_cove_rolls_on_the_face_past_it() {
    let radii = [0.5, 1.0, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0];
    let rows = [
        (
            5.0,
            [
                1.458_774_253_4,
                5.859_423_811_2,
                11.522_264_341_6,
                15.074_047_364_6,
                19.109_087_816_3,
                23.629_642_043,
                37.069_938_785_8,
                53.593_967_546_6,
                96.033_865_054_8,
            ],
        ),
        (
            6.5,
            [
                1.457_406_996_6,
                5.853_568_789_6,
                11.510_342_430_4,
                15.058_239_269_2,
                19.088_819_435_2,
                23.604_337_342,
                37.029_518_295_7,
                53.534_824_362_6,
                95.926_484_608_9,
            ],
        ),
        (
            12.0,
            [
                1.451_350_758_4,
                5.828_982_145_7,
                11.461_726_485_8,
                14.994_512_172_7,
                19.007_910_416_1,
                23.504_173_028_5,
                36.872_135_644_8,
                53.307_244_744_4,
                95.519_575_792_8,
            ],
        ),
    ];
    let mut wrong = vec![];
    for (cove, takes) in rows {
        for turned in [false, true] {
            let b = wall(cove, turned);
            let way = if turned { -1.0 } else { 1.0 };
            let side = [30.9, 15.0].map(|z| [way * 15.0, way * front(cove, z), z]);
            let edges = edges_at(&b, &side);
            for (r, want) in radii.into_iter().zip(takes) {
                let what = format!("cove {cove}, round {r}, turned {turned}");
                match round(&b, &edges, r) {
                    Ok(made) => {
                        sound(&what, &made);
                        let off = vol(&b) - vol(&made) - want;
                        if off.abs() > 1e-5 {
                            wrong.push(format!("{what}: off by {off:e}"));
                        }
                    }
                    // one row's run is not divided into its pieces: refused by name, never wrong
                    Err(InsertError::Unrolled {
                        why: RollWhy::PartedEnd { .. },
                        ..
                    }) if (cove, r) == (12.0, 2.0) => {}
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The round of 2 past the cove of 6.5 holds a net read backwards to its distance from the whole: that is paid for
/// with the rest. The report's work is all that was charged, a grant well past it gives the same work, and one short
/// of it, by one or by any more, is exhausted.
#[test]
fn a_round_past_a_cove_is_paid_for_to_the_last_step() {
    let b = wall(6.5, false);
    let edges = edges_at(&b, &[30.9, 15.0].map(|z| [15.0, front(6.5, z), z]));
    let doc = Document::default();
    let run = |grant: u64| {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let mut own = PlainCx::with_budget(grant);
        let made = blend(&b, &[ask], &mut own.cx(&doc));
        let told = made.map(|d| d.done.report.work).map_err(|e| e.kind());
        (told, own.charged())
    };
    let (told, work) = run(1 << 40);
    assert_eq!(told, Ok(work));
    // steps of the blend are granted a share of what is left, so its own work alone is not enough
    assert_eq!(run(10_000_000), (Ok(work), work));
    let last = (1..=400).step_by(7).map(|k| work - k);
    for grant in (0..work)
        .step_by(usize::try_from(work / 30).unwrap())
        .chain(last)
    {
        assert_eq!(run(grant).0, Err(ErrorKind::Exhausted), "{grant} of {work}");
    }
}
