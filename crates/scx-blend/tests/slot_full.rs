// Written for solidcorex. Apache-2.0.
//! Issue #2675: a round or chamfer all round the end of a slot-shaped body, or round the floor of
//! a slot-shaped pocket, of half the slot's width: its flat is used up.
//!
//! The outline is `r` about a segment `long`, so what lies `w` in from it has the area
//! `2 long (r - w) + pi (r - w)^2`, and a blend takes (a pocket's floor: leaves standing) the
//! integral of `(2 long + 2 pi r) w - pi w^2` up its section: `w` is `s (1 - cos)` over `s sin` for
//! a round of `s`, whose integrals are `s^2 (1 - pi/4)` and `s^3 (5/3 - pi/2)`; for a chamfer
//! `s^2 / 2` and `s^3 / 3`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{arc, cut, extrude_in, line, mm, union, vol, with_cx};

/// A slot's outline: `r` about the segment from `-long / 2` to `long / 2` on x.
#[derive(Clone, Copy, Debug)]
struct Slot {
    long: f64,
    r: f64,
}

impl Slot {
    /// The outline `w` in, each end in the arcs that `cuts` (degrees from its start) make of it.
    fn outline(&self, w: f64, cuts: &[f64]) -> Vec<Segment> {
        let (h, r) = (0.5 * self.long, self.r - w);
        let end = |x: f64, from: f64| {
            let mut at = vec![0.0];
            at.extend_from_slice(cuts);
            at.push(180.0);
            at.windows(2)
                .map(|p| {
                    arc(
                        [x, 0.0],
                        r,
                        (from + p[0]).to_radians(),
                        (p[1] - p[0]).to_radians(),
                    )
                })
                .collect::<Vec<_>>()
        };
        let mut all = vec![line([-h, -r], [h, -r])];
        all.extend(end(h, -90.0));
        all.push(line([h, r], [-h, r]));
        all.extend(end(-h, 90.0));
        all
    }

    fn area(&self) -> f64 {
        2.0 * self.long * self.r + PI * self.r * self.r
    }

    /// What a blend of `s` all round takes.
    fn taken(&self, s: f64, round: bool) -> f64 {
        let (one, two) = if round {
            (s * s * (1.0 - PI / 4.0), s * s * s * (5.0 / 3.0 - PI / 2.0))
        } else {
            (s * s / 2.0, s * s * s / 3.0)
        };
        (2.0 * self.long + 2.0 * PI * self.r) * one - PI * two
    }
}

/// How the part is made.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    /// Extruded from its outline.
    Drawn,
    /// Extruded, each end two quarter arcs.
    Quarters,
    /// Extruded, each end's arc in two unlike pieces.
    Uneven,
    /// A block and two cylinders joined, their seams at this angle (degrees).
    Joined(f64),
}

/// The slot over `z0` to `z1` of `f`.
fn body(s: Slot, f: &Frame, z0: f64, z1: f64, way: Way) -> Brep {
    match way {
        Way::Drawn => extrude_in(f, s.outline(0.0, &[]), vec![], z0, z1),
        Way::Quarters => extrude_in(f, s.outline(0.0, &[90.0]), vec![], z0, z1),
        Way::Uneven => extrude_in(f, s.outline(0.0, &[35.0]), vec![], z0, z1),
        Way::Joined(seam) => {
            let z = Vec3::from(f.z());
            let at = |x: f64, y: f64| f.origin() + *f.x() * x + *f.y() * y + z * z0;
            let corner = Frame::new(at(-0.5 * s.long, -s.r), z, *f.x()).unwrap();
            let size = [s.long, 2.0 * s.r, z1 - z0].map(mm);
            let mut b = with_cx(|cx| scx_make::block(&corner, size, cx).unwrap().body);
            for x in [0.5 * s.long, -0.5 * s.long] {
                let (sn, c) = fmath::sin_cos(seam.to_radians());
                let g = Frame::new(at(x, 0.0), z, *f.x() * c + *f.y() * sn).unwrap();
                let post = with_cx(|cx| {
                    scx_make::cylinder(&g, mm(s.r), mm(z1 - z0), cx)
                        .unwrap()
                        .body
                });
                b = union(&b, &post);
            }
            b
        }
    }
}

/// The edges in `f`'s plane `z` up, all within the slot's outline and a little.
fn rim(b: &Brep, f: &Frame, z: f64, s: Slot) -> Vec<EdgeId> {
    let near = |p: Point3| {
        let v = p - f.origin();
        (v.dot(Vec3::from(f.z())) - z).abs() < 1e-7
            && v.dot(*f.x()).abs() < 0.5 * s.long + s.r + 1e-6
            && v.dot(*f.y()).abs() < s.r + 1e-6
    };
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|&t| near(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn made(
    proofs: Proofs,
    b: &Brep,
    edges: &[EdgeId],
    s: f64,
    round: bool,
) -> Result<Blended, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(s)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx)
}

const TILT: [f64; 3] = [40.0, -25.0, 7.0];

fn tilted() -> Frame {
    let z = Vec3::new(0.3, -0.5, 0.8);
    Frame::new(
        Point3::new(TILT[0], TILT[1], TILT[2]),
        z,
        Vec3::new(0.7, 0.6, 0.1),
    )
    .unwrap()
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The part with a slot-shaped flat (`s`, `z` up `f`), a post 4 half widths high or a pocket as deep
/// in a block, and its volume.
fn part(s: Slot, f: &Frame, way: Way, pocket: bool) -> (Brep, f64, f64) {
    let high = 4.0 * s.r;
    if !pocket {
        return (body(s, f, 0.0, high, way), high, s.area() * high);
    }
    let (x, y) = (s.long + 4.0 * s.r, 4.0 * s.r);
    let ring = crate::sc::rect([-x, -y], [x, y]);
    let stock = extrude_in(f, ring, vec![], -s.r, high);
    let b = cut(&stock, &body(s, f, 0.0, high + s.r, way));
    (b, 0.0, 4.0 * x * y * (high + s.r) - s.area() * high)
}

/// The blend built at half the width: sound, its volume by hand, the flat gone, one face for each edge
/// asked, and nothing at the flat's height but the line where the sides meet.
fn check(case: &str, s: Slot, f: &Frame, way: Way, pocket: bool, near: f64) {
    let (b, z, full) = part(s, f, way, pocket);
    let edges = rim(&b, f, z, s);
    let sign = if pocket { 1.0 } else { -1.0 };
    for proofs in BOTH {
        for round in [true, false] {
            let case = format!("{case} {way:?} pocket {pocket} {proofs:?} round {round}");
            let m = made(proofs, &b, &edges, s.r, round).unwrap_or_else(|e| panic!("{case}: {e}"));
            let out = &m.done.body;
            crate::sc::sound(&case, out);
            let want = full + sign * s.taken(s.r, round);
            let got = vol(out);
            assert!(crate::sc::rel(got, want) < near, "{case}: {got} for {want}");
            assert_eq!(
                out.faces().len(),
                b.faces().len() - 1 + edges.len(),
                "{case}"
            );
            for e in &edges {
                assert_eq!(
                    m.made.iter().filter(|x| x.edge() == *e).count(),
                    1,
                    "{case}"
                );
            }
            assert!(out.removed().is_empty(), "{case}");
            assert_eq!(rim(out, f, z, s).len(), 1, "{case}");
        }
    }
}

/// The issue's slot, 14 by 6 and 12 high: 432 + 135 pi (856.115008) rounded by 3 and
/// 504 + 90 pi (786.743339) chamfered, and 2.99 beside
/// them as before.
#[test]
fn a_slot_s_end_blended_by_half_its_width() {
    let s = Slot { long: 8.0, r: 3.0 };
    assert!((s.area() * 12.0 - s.taken(3.0, true) - (432.0 + 135.0 * PI)).abs() < 1e-9);
    assert!((s.area() * 12.0 - s.taken(3.0, false) - (504.0 + 90.0 * PI)).abs() < 1e-9);
    for way in [Way::Drawn, Way::Quarters] {
        for pocket in [false, true] {
            check("the slot", s, &Frame::WORLD, way, pocket, 1e-12);
            let (b, z, full) = part(s, &Frame::WORLD, way, pocket);
            let sign = if pocket { 1.0 } else { -1.0 };
            for round in [true, false] {
                let m = made(
                    Proofs::Prove,
                    &b,
                    &rim(&b, &Frame::WORLD, z, s),
                    2.99,
                    round,
                );
                let (got, want) = (
                    vol(&m.unwrap().done.body),
                    full + sign * s.taken(2.99, round),
                );
                assert!((got - want).abs() < 1e-6, "2.99 {round}: {got} for {want}");
            }
        }
    }
}

/// Wherever it stands and wherever the seams of its ends are, there they stay.
#[test]
fn a_slot_anywhere_and_its_seams_anywhere() {
    let s = Slot { long: 8.0, r: 3.0 };
    for pocket in [false, true] {
        check("tilted", s, &tilted(), Way::Uneven, pocket, 1e-10);
        for seam in [0.0, 90.0, 35.0, 35.128, 70.244, 108.862] {
            check("seam", s, &Frame::WORLD, Way::Joined(seam), pocket, 1e-10);
        }
        for (long, r) in [(0.5, 3.0), (1.0, 0.1), (700.0, 100.0)] {
            check(
                "size",
                Slot { long, r },
                &tilted(),
                Way::Drawn,
                pocket,
                1e-9,
            );
        }
    }
    let far = Frame::new(
        Point3::new(9e3, -7e3, 5e3),
        Vec3::X,
        Vec3::new(0.0, 0.6, 0.8),
    )
    .unwrap();
    check("far", s, &far, Way::Quarters, false, 1e-9);
}

/// Two ends that differ by 9e-7, 3 and 3.0000009: the answer is one, whichever edge the outline starts at. The
/// least is the half width that may not be passed, and what the wider end leaves is recorded.
#[test]
fn ends_a_hair_unlike_answer_alike_from_any_start() {
    let (r, q) = (3.0, 3.0 + 9e-7);
    let outline = [
        line([-4.0, -r], [4.0, -q]),
        arc([4.0, 0.0], q, -PI / 2.0, PI),
        line([4.0, q], [-4.0, r]),
        arc([-4.0, 0.0], r, PI / 2.0, PI),
    ];
    let s = Slot { long: 8.0, r };
    for proofs in BOTH {
        for round in [true, false] {
            for d in [-4e-7, 0.0, 4e-7, 1.4e-6] {
                let mut first = None;
                for start in 0..4 {
                    let case = format!("{proofs:?} round {round} {d:+e} from {start}");
                    let mut ring = outline.to_vec();
                    ring.rotate_left(start);
                    let b = extrude_in(&Frame::WORLD, ring, vec![], 0.0, 12.0);
                    let edges = rim(&b, &Frame::WORLD, 12.0, s);
                    assert_eq!(edges.len(), 4, "{case}");
                    match made(proofs, &b, &edges, 3.0 + d, round) {
                        Ok(m) => {
                            assert!(d <= 0.0, "{case}");
                            let out = &m.done.body;
                            crate::sc::sound(&case, out);
                            assert_eq!(rim(out, &Frame::WORLD, 12.0, s).len(), 1, "{case}");
                            // at least what the wider end has past the size, all along
                            let gone = out.removed();
                            assert_eq!(gone.len(), 1, "{case}");
                            assert!(gone[0].area >= 16.0 * (9e-7 - d), "{case}");
                            let v = vol(out);
                            assert!((v - *first.get_or_insert(v)).abs() < 1e-9, "{case}");
                        }
                        Err(InsertError::TooLarge { fits, .. }) => {
                            assert!(d > 0.0 && fits == 3.0, "{case}: {fits}");
                        }
                        Err(e) => panic!("{case}: {e}"),
                    }
                }
            }
        }
    }
}

/// What `s - 3` gives on `b`'s flat: the flat, the body at 3, a refusal naming 3, or another refusal.
#[derive(Debug, PartialEq)]
enum Gives {
    Flat,
    Half,
    Past,
    Refused,
}

/// The blend of `3 + d` on the slot 8 long, sound and of the volume its size asks.
fn gives(proofs: Proofs, b: &Brep, z: f64, full: f64, round: bool, d: f64) -> Gives {
    let s = Slot { long: 8.0, r: 3.0 };
    let edges = rim(b, &Frame::WORLD, z, s);
    let case = format!("z {z} {proofs:?} round {round} {d:+e}");
    let out = match made(proofs, b, &edges, 3.0 + d, round) {
        Ok(m) => m.done.body,
        Err(InsertError::TooLarge { fits, .. }) if (fits - 3.0).abs() < 1e-12 => {
            return Gives::Past;
        }
        Err(e) => {
            assert!(!matches!(e, InsertError::Finish(..)), "{case}: {e}");
            return Gives::Refused;
        }
    };
    crate::sc::sound(&case, &out);
    let sign = if z == 0.0 { 1.0 } else { -1.0 };
    let asked = full + sign * s.taken(3.0 + d, round);
    // 3 (16 + 6 pi) is the most a unit of the size takes
    let gone: f64 = out.removed().iter().map(|r| r.bound).sum();
    let off = (vol(&out) - asked).abs();
    assert!(
        off <= gone + 1e-9 && gone <= 110.0 * d.abs(),
        "{case}: {off} of {gone}"
    );
    let area: f64 = out.removed().iter().map(|r| r.area).sum();
    if rim(&out, &Frame::WORLD, z, s).len() == 1 {
        assert!(
            area >= -16.0 * d && area <= -17.0 * d + 1e-12,
            "{case}: {area}"
        );
        Gives::Half
    } else {
        assert_eq!(area, 0.0, "{case}");
        Gives::Flat
    }
}

/// Sizes about half the width. The flat left is twice what the size is short of half, and goes, recorded,
/// only where that is thinner than the resolution of 1e-5; at 5e-6 short it is just that, and never goes.
/// Past half no size builds.
#[test]
fn sizes_about_half_the_width() {
    let s = Slot { long: 8.0, r: 3.0 };
    for pocket in [false, true] {
        let (b, z, full) = part(s, &Frame::WORLD, Way::Drawn, pocket);
        for proofs in BOTH {
            for round in [true, false] {
                let on = |d: f64| gives(proofs, &b, z, full, round, d);
                for d in [-1e-3, -1e-4, -1.1e-5] {
                    assert_eq!(on(d), Gives::Flat, "{d}");
                }
                for d in [-1e-5, -6e-6, -5.01e-6, -5e-6] {
                    assert!(matches!(on(d), Gives::Flat | Gives::Refused), "{d}");
                }
                for d in [-4.99e-6, -1e-6, -1e-9, 0.0] {
                    assert_eq!(on(d), Gives::Half, "{d}");
                }
                for d in [1e-9, 1e-6, 1e-5, 2e-5, 1e-3, 0.5] {
                    assert_eq!(on(d), Gives::Past, "{d}");
                }
            }
        }
    }
}

/// A rim that records 0.1, its ends too, is no leave to build another size: 2.92 and 2.99 keep their flat,
/// 3 is built, its rails as loose as the edges they come of, and 3.08 is past it.
#[test]
fn a_loose_rim_is_blended_by_the_size_asked() {
    let s = Slot { long: 8.0, r: 3.0 };
    for pocket in [false, true] {
        let (b, z, full) = part(s, &Frame::WORLD, Way::Drawn, pocket);
        let edges = rim(&b, &Frame::WORLD, z, s);
        let loose = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(mm(0.1)).unwrap(),
            basis: Basis::Measured,
        }));
        let mut d = b.edit();
        for &e in &edges {
            for v in b.edge(e).unwrap().ends() {
                d.vertex_mut(v).unwrap().accuracy.clone_from(&loose);
            }
            d.edge_mut(e).unwrap().accuracy.clone_from(&loose);
        }
        let b = d.finish(&Document::default()).unwrap().0;
        let sign = if pocket { 1.0 } else { -1.0 };
        for round in [true, false] {
            for (size, along) in [(2.92, 4), (2.99, 4), (3.0, 1)] {
                let case = format!("{pocket} {round} {size}");
                let out = match made(Proofs::Prove, &b, &edges, size, round) {
                    Ok(m) => m.done.body,
                    // (a flat narrower than its own rim is known may be refused, never dropped)
                    Err(e) => {
                        assert!(size < 3.0, "{case}: {e}");
                        continue;
                    }
                };
                assert_eq!(rim(&out, &Frame::WORLD, z, s).len(), along, "{case}");
                let want = full + sign * s.taken(size, round);
                assert!((vol(&out) - want).abs() < 1e-6, "{case}");
                if size == 3.0 {
                    let wide = |e: &scx_brep::Edge<'_>| {
                        e.accuracy().is_some_and(|r| r.acc.length() >= mm(0.1))
                    };
                    assert_eq!(out.edges().filter(wide).count(), edges.len(), "{case}");
                }
            }
            let past = made(Proofs::Prove, &b, &edges, 3.08, round);
            assert!(
                matches!(past, Err(InsertError::TooLarge { fits, .. }) if fits == 3.0),
                "{past:?}"
            );
        }
    }
}

/// The work of the blend by `r` of `asks` on `b` within `limit`.
fn within(b: &Brep, asks: &[BlendAsk], limit: Option<u64>) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, asks, &mut cx)
}

fn round_of(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// One allowance pays for the reading, the build and the other picks: a slot whose sides are cut in many
/// pieces, and one beside many more slots, build on just the work they take and are ended on a unit less.
#[test]
fn a_slot_s_end_is_paid_for_once() {
    let s = Slot { long: 8.0, r: 3.0 };
    let divided = |n: u32| {
        let cut = |a: [f64; 2], b: [f64; 2]| {
            let at = move |k: u32| {
                let t = f64::from(k) / f64::from(n);
                [a[0] + (b[0] - a[0]) * t, a[1]]
            };
            (0..n).map(move |k| line(at(k), at(k + 1)))
        };
        let mut ring: Vec<Segment> = cut([-4.0, -3.0], [4.0, -3.0]).collect();
        ring.push(arc([4.0, 0.0], 3.0, -PI / 2.0, PI));
        ring.extend(cut([4.0, 3.0], [-4.0, 3.0]));
        ring.push(arc([-4.0, 0.0], 3.0, PI / 2.0, PI));
        extrude_in(&Frame::WORLD, ring, vec![], 0.0, 12.0)
    };
    // the slot's post on a plate with `n` slots through it in a row beside it
    let beside = |n: u32| {
        let hole = |k: u32| {
            let y = 12.0 + 8.0 * f64::from(k);
            vec![
                line([-4.0, y - 3.0], [4.0, y - 3.0]),
                arc([4.0, y], 3.0, -PI / 2.0, PI),
                line([4.0, y + 3.0], [-4.0, y + 3.0]),
                arc([-4.0, y], 3.0, PI / 2.0, PI),
            ]
        };
        let ring = crate::sc::rect([-10.0, -10.0], [10.0, 20.0 + 8.0 * f64::from(n)]);
        let plate = extrude_in(&Frame::WORLD, ring, (0..n).map(hole).collect(), -5.0, 0.0);
        union(&plate, &body(s, &Frame::WORLD, 0.0, 12.0, Way::Drawn))
    };
    for b in [divided(20), divided(80), beside(10), beside(40)] {
        let edges = rim(&b, &Frame::WORLD, 12.0, s);
        let top = [round_of(edges, 3.0)];
        let whole = within(&b, &top, None).unwrap().done.report.work;
        assert!(within(&b, &top, Some(whole)).is_ok());
        for limit in [whole - 1, whole / 2, 1] {
            match within(&b, &top, Some(limit)) {
                Err(InsertError::Exhausted(x)) => assert_eq!(x.limit, limit),
                o => panic!("{limit} of {whole}: {o:?}"),
            }
        }
        // the foot's round has what the top left, which here is nothing
        let foot = rim(&b, &Frame::WORLD, 0.0, s);
        let both = [top[0].clone(), round_of(foot, 0.5)];
        assert!(within(&b, &both, None).is_ok());
        let short = within(&b, &both, Some(whole));
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
    }
}

/// A side drawn in two pieces, at another place on each side, one of them a wall that goes on past its
/// vertex: the line where the sides meet has a vertex over each.
#[test]
fn a_side_in_two_pieces() {
    let s = Slot { long: 8.0, r: 3.0 };
    let ends = |x: f64, a: f64| arc([x, 0.0], 3.0, a, PI);
    let outline = vec![
        line([-4.0, -3.0], [1.0, -3.0]),
        line([1.0, -3.0], [4.0, -3.0]),
        ends(4.0, -PI / 2.0),
        line([4.0, 3.0], [-2.0, 3.0]),
        line([-2.0, 3.0], [-4.0, 3.0]),
        ends(-4.0, PI / 2.0),
    ];
    let b = extrude_in(&tilted(), outline, vec![], 0.0, 12.0);
    let edges = rim(&b, &tilted(), 12.0, s);
    for round in [true, false] {
        let out = made(Proofs::Prove, &b, &edges, 3.0, round)
            .unwrap()
            .done
            .body;
        crate::sc::sound("two pieces", &out);
        let want = s.area() * 12.0 - s.taken(3.0, round);
        assert!(crate::sc::rel(vol(&out), want) < 1e-11, "{round}");
        let cuts = edges.len() - 4;
        assert_eq!(rim(&out, &tilted(), 12.0, s).len(), 1 + cuts, "{round}");
    }
}

/// Both ends of one post in one request, and one after the other: 3 off each, 5 mm of wall between them.
#[test]
fn both_ends_of_a_slot_post() {
    let s = Slot { long: 8.0, r: 3.0 };
    let b = body(s, &Frame::WORLD, 0.0, 11.0, Way::Drawn);
    let mut edges = rim(&b, &Frame::WORLD, 11.0, s);
    edges.extend(rim(&b, &Frame::WORLD, 0.0, s));
    for round in [true, false] {
        let m = made(Proofs::Prove, &b, &edges, 3.0, round).unwrap();
        crate::sc::sound("both ends", &m.done.body);
        let want = s.area() * 11.0 - 2.0 * s.taken(3.0, round);
        assert!(crate::sc::rel(vol(&m.done.body), want) < 1e-12, "{round}");
        assert_eq!(m.made.len(), 8);
    }
}

/// A post on a plate, its foot rounded by 1 in the same request; and a bore from below that ends under
/// the round's top, clear of it: both build beside the end.
#[test]
fn what_stands_beside_the_blend_stays() {
    let s = Slot { long: 8.0, r: 3.0 };
    let post = body(s, &Frame::WORLD, 0.0, 12.0, Way::Drawn);
    let plate = crate::sc::block([-20.0, -20.0, -5.0], [40.0, 40.0, 5.0]);
    let b = union(&plate, &post);
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(rim(&b, &Frame::WORLD, 0.0, s), 1.0),
        ask(rim(&b, &Frame::WORLD, 12.0, s), 3.0),
    ];
    let m = with_cx(|cx| blend(&b, &asks, cx)).unwrap();
    crate::sc::sound("a foot", &m.done.body);
    // the foot's fillet: 1 - pi/4 over the rim, its moment about the wall 5/3 - pi/2 all round
    let foot = (16.0 + 6.0 * PI) * (1.0 - PI / 4.0) + PI * (5.0 / 3.0 - PI / 2.0);
    let want = 8000.0 + s.area() * 12.0 - s.taken(3.0, true) + foot;
    let got = vol(&m.done.body);
    assert!(crate::sc::rel(got, want) < 1e-11, "{got} for {want}");
    assert_eq!(m.made.iter().filter(|x| x.ask() == 1).count(), 4);

    // to 1.5 under the top, 1 wide: within the round's own ball. To 0.5: the round would open it
    for (top, builds) in [(10.5, true), (11.95, false)] {
        let bore = crate::sc::cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 1.0, top + 1.0);
        let b = cut(&post, &bore);
        let r = made(
            Proofs::Prove,
            &b,
            &rim(&b, &Frame::WORLD, 12.0, s),
            3.0,
            true,
        );
        let want = s.area() * 12.0 - s.taken(3.0, true) - PI * top;
        match r {
            Ok(m) => {
                crate::sc::sound("a bore", &m.done.body);
                assert!(crate::sc::rel(vol(&m.done.body), want) < 1e-11, "{top}");
            }
            Err(e) => assert!(!builds, "{top}: {e}"),
        }
        assert!(builds || top > 11.0);
    }
}

/// A hole through the walls where the blend would come down is not cut off quietly.
#[test]
fn a_hole_in_the_blend_s_way_is_refused_or_right() {
    let s = Slot { long: 8.0, r: 3.0 };
    let post = body(s, &Frame::WORLD, 0.0, 12.0, Way::Drawn);
    for (z, builds) in [(5.0, true), (9.5, false)] {
        let bore = crate::sc::cylinder([0.0, -9.0, z], [0.0, 1.0, 0.0], 1.0, 18.0);
        let b = cut(&post, &bore);
        for round in [true, false] {
            let r = made(
                Proofs::Prove,
                &b,
                &rim(&b, &Frame::WORLD, 12.0, s),
                3.0,
                round,
            );
            if builds {
                let got = vol(&r.unwrap().done.body);
                let want = s.area() * 12.0 - s.taken(3.0, round) - 6.0 * PI;
                assert!(crate::sc::rel(got, want) < 1e-11, "{got} for {want}");
            } else {
                assert!(r.is_err(), "{round}");
            }
        }
    }
}

/// A rim a ten-millionth off the ideal slot, as a solved sketch leaves it: built, its edges saying so.
#[test]
fn a_slot_a_little_off() {
    let s = Slot { long: 8.0, r: 3.0 };
    let o = 1e-7;
    let ends = |x: f64, y: f64, a: f64| arc([x, y], 3.0, a, PI);
    let outline = vec![
        line([-4.0, -3.0], [4.0, -3.0 + o]),
        ends(4.0, o, -PI / 2.0),
        line([4.0, 3.0 + o], [-4.0, 3.0]),
        ends(-4.0, 0.0, PI / 2.0),
    ];
    let b = extrude_in(&Frame::WORLD, outline, vec![], 0.0, 12.0);
    let edges = rim(&b, &Frame::WORLD, 12.0, s);
    assert_eq!(edges.len(), 4);
    for round in [true, false] {
        let out = made(Proofs::Prove, &b, &edges, 3.0, round)
            .unwrap()
            .done
            .body;
        crate::sc::sound("a little off", &out);
        let want = s.area() * 12.0 - s.taken(3.0, round);
        assert!((vol(&out) - want).abs() < 1e-4, "{round}");
    }
}

/// A ring slot: a slot-shaped wall 2 thick, both rims of its top blended by 1, and a groove of the same shape, its
/// floor's rims. The two rounds or chamfers meet in a line all round, as they did.
#[test]
fn a_ring_slot_by_half_its_width() {
    let (outer, inner) = (Slot { long: 8.0, r: 5.0 }, Slot { long: 8.0, r: 3.0 });
    let of = |s: Slot, z0: f64, z1: f64| body(s, &Frame::WORLD, z0, z1, Way::Drawn);
    let wall = cut(&of(outer, 0.0, 6.0), &of(inner, -1.0, 7.0));
    let stock = crate::sc::block([-20.0, -20.0, -5.0], [40.0, 40.0, 11.0]);
    let groove = cut(&stock, &wall);
    let area = outer.area() - inner.area();
    for (b, z, full, sign) in [
        (&wall, 6.0, 6.0 * area, -1.0),
        (&groove, 0.0, 17600.0 - 6.0 * area, 1.0),
    ] {
        let edges: Vec<EdgeId> = rim(b, &Frame::WORLD, z, outer);
        assert_eq!(edges.len(), 8);
        for round in [true, false] {
            let m = made(Proofs::Prove, b, &edges, 1.0, round)
                .unwrap_or_else(|e| panic!("{z} {round}: {e}"));
            crate::sc::sound("a ring", &m.done.body);
            let per = if round { 1.0 - PI / 4.0 } else { 0.5 };
            // the middle line of the wall is 16 + 8 pi long, the two corners even about it
            let want = full + sign * (32.0 + 16.0 * PI) * per;
            let got = vol(&m.done.body);
            assert!(
                crate::sc::rel(got, want) < 1e-11,
                "{z} {round}: {got} for {want}"
            );
        }
    }
}

/// The rim asked edge by edge, and with one side at 2.5: the first is the whole rim's, the second no slot's
/// end, built right or refused.
#[test]
fn the_rim_asked_edge_by_edge() {
    let s = Slot { long: 8.0, r: 3.0 };
    let b = body(s, &Frame::WORLD, 0.0, 12.0, Way::Drawn);
    let edges = rim(&b, &Frame::WORLD, 12.0, s);
    let ask = |e: EdgeId, r: f64| BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let each: Vec<BlendAsk> = edges.iter().map(|&e| ask(e, 3.0)).collect();
    let m = with_cx(|cx| blend(&b, &each, cx)).unwrap();
    crate::sc::sound("each", &m.done.body);
    let want = s.area() * 12.0 - s.taken(3.0, true);
    assert!(crate::sc::rel(vol(&m.done.body), want) < 1e-12);
    for (i, e) in edges.iter().enumerate() {
        assert!(m.made.iter().any(|x| x.edge() == *e && x.ask() == i));
    }
    let mut unlike = each;
    unlike[0] = ask(edges[0], 2.5);
    if let Ok(m) = with_cx(|cx| blend(&b, &unlike, cx)) {
        crate::sc::sound("unlike", &m.done.body);
        assert!(vol(&m.done.body) > want);
    }
}
