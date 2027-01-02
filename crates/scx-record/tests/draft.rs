// Written for solidcorex. Apache-2.0.
//! The drafted wall's record (row `PF1498`): a tapered extrusion's wall over a line, a
//! circle, an ellipse and a rational NURBS arc reads back as the same procedural surface,
//! to the bit, in binary and in text, and so do its reversals in either direction and the
//! wall a rigid motion has placed. Records the writer never makes (a direction not unit to
//! the bit, the identity stated as a placement, a reversal an earlier choice reaches) are
//! refused as not canonical.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use core::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_record::{ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, Writer};
use scx_surface::{DraftWall, Procedural, Surface, extend};

fn bin<T: Record>(v: &T) -> Vec<u8> {
    let mut w = Writer::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn txt<T: Record>(v: &T) -> String {
    let mut w = TextWriter::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn from_bin<T: Record>(bytes: &[u8]) -> Result<T, ReadError> {
    let mut r = Reader::new(bytes);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn from_txt<T: Record>(text: &str) -> Result<T, ReadError> {
    let mut r = TextReader::new(text);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// A coarse resolution: each record is read back by fitting the wall's net again, and a
/// coarse aim keeps the nets (and the test) small.
fn res() -> Resolution {
    Resolution::new(Length::from_mm(0.2)).unwrap()
}

/// `g` over `range` raised along `up` over `0..h`, leaning `slope` to its left.
fn wall(g: Curve, range: (f64, f64), up: Vec3, slope: f64, h: f64) -> Surface {
    let w = DraftWall::new(
        &g,
        ext(range.0, range.1),
        up,
        slope,
        ext(0.0, h),
        res().approx(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(w).unwrap()))
}

/// The quarter circle of radius `r` from `(r, 0)` to `(0, r)` as a rational quadratic.
fn nurbs_quarter(r: f64) -> Curve {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[r, 0.0, 0.0], [r, r, 0.0], [0.0, r, 0.0]];
    let w = vec![1.0, FRAC_1_SQRT_2, 1.0];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, Some(w)).unwrap()))
}

fn surfaces() -> Vec<(&'static str, Surface)> {
    let frame = Frame::new(
        Point3::new(12.5, -3.25, 4.0),
        Vec3::Z,
        Vec3::new(0.6, 0.8, 0.0),
    )
    .unwrap();
    let line = Line::new(Point3::new(1.0, 2.0, 0.0), Vec3::new(3.0, -1.0, 0.0)).unwrap();
    let circle = Circle::new(frame, Length::from_mm(7.5), Sense::Forward).unwrap();
    let ellipse = Ellipse::new(
        Frame::WORLD,
        Length::from_mm(9.0),
        Length::from_mm(4.0),
        Sense::Forward,
    )
    .unwrap();
    vec![
        (
            "line",
            wall(Curve::Line(line), (0.0, 1.5), Vec3::Z, 0.1, 6.0),
        ),
        (
            "circle quarter, leaning out",
            wall(
                Curve::Circle(circle),
                (0.0, core::f64::consts::FRAC_PI_2),
                Vec3::Z,
                -0.2,
                3.0,
            ),
        ),
        (
            "ellipse whole turn",
            wall(
                Curve::Ellipse(ellipse),
                (0.0, core::f64::consts::TAU),
                Vec3::Z,
                0.05,
                5.0,
            ),
        ),
        (
            "rational quarter",
            wall(nurbs_quarter(10.0), (0.0, 1.0), Vec3::Z, 0.15, 4.0),
        ),
    ]
}

fn procedural(s: &Surface) -> &Procedural {
    let Surface::Procedural(p) = s else {
        panic!("not procedural")
    };
    p
}

fn reversed(s: &Surface, axis: ParamAxis) -> Surface {
    Surface::Procedural(Arc::new(procedural(s).reversed(axis).0))
}

fn placed(s: &Surface, a: &Affine) -> Surface {
    Surface::Procedural(Arc::new(procedural(s).transformed(a).unwrap().0))
}

fn reads_back(name: &str, s: &Surface) {
    let b = bin(s);
    let back: Surface = from_bin(&b).unwrap();
    assert_eq!(&back, s, "{name}");
    assert_eq!(bin(&back), b, "{name}");
    let t = txt(s);
    let back: Surface = from_txt(&t).unwrap();
    assert_eq!(&back, s, "{name} (text)");
    assert_eq!(txt(&back), t, "{name} (text)");
}

/// A polynomial curve's wall, whose net is ruled between two fitted rows.
fn ruled() -> Surface {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [20.0, 5.0, 0.0],
        [30.0, 5.0, 0.0],
    ];
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    wall(g, (0.0, 1.0), Vec3::Z, 0.1, 6.0)
}

/// The fold check and the fits of a wall are paid from the reader's budget and ended by its stop, also
/// those that ask whether an earlier choice of reversals gives the same face: a record of a wall
/// reversed both ways is fitted again for each. One that ran out there isn't taken as if none did.
#[test]
fn a_wall_is_built_again_within_the_readers_budget() {
    let mut walls = surfaces();
    walls.push(("ruled", ruled()));
    for (name, s) in walls {
        let both = reversed(&reversed(&s, ParamAxis::U), ParamAxis::V);
        let mut paid = Vec::new();
        for face in [s, both] {
            let bytes = bin(&face);
            let read = |limit: u64, stop: &Stop| {
                let mut r = Reader::new(&bytes).within(Budget::new(limit), stop);
                let back = Surface::take(&mut r);
                (back, r.work().0.used())
            };
            let (go, set) = (Stop::new(), Stop::new());
            set.set();
            let (back, used) = read(u64::MAX, &go);
            assert_eq!(back.unwrap(), face, "{name}");
            assert!(used > 1, "{name}: {used}");
            assert_eq!(read(used, &go).0.unwrap(), face, "{name}");
            let step = usize::try_from(used / 40).unwrap().max(1);
            for limit in (0..used).step_by(step).chain([used - 1]) {
                let e = read(limit, &go).0.unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{name}, {limit}: {e:?}");
            }
            let e = read(u64::MAX, &set).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Cancelled, "{name}: {e:?}");
            paid.push(used);
        }
        assert!(paid[1] >= paid[0], "{name}: {paid:?}");
    }
}

/// Each wall, and each reversal of it, reads back to the bit and writes the same record
/// again.
#[test]
fn a_drafted_wall_reads_back_to_the_bit() {
    for (name, s) in surfaces() {
        let u = reversed(&s, ParamAxis::U);
        let v = reversed(&s, ParamAxis::V);
        let uv = reversed(&u, ParamAxis::V);
        for (how, s) in [("as made", s), ("u", u), ("v", v), ("both", uv)] {
            reads_back(&format!("{name} {how}"), &s);
        }
    }
}

/// A wall a rigid motion has placed (a moved or patterned body's face) reads back to the
/// bit: its net is the unplaced net mapped once, which the reader maps again.
#[test]
fn a_placed_drafted_wall_reads_back_to_the_bit() {
    let turn =
        Affine::rotation(Point3::new(1.0, -2.0, 0.5), Vec3::new(0.3, 0.4, 1.0), 0.7).unwrap();
    let mirror = Affine::reflection(Point3::new(0.0, 5.0, 0.0), Vec3::new(0.0, 1.0, 0.2)).unwrap();
    for (name, s) in surfaces() {
        for (how, a) in [("turned", &turn), ("mirrored", &mirror)] {
            let p = placed(&s, a);
            reads_back(&format!("{name} {how}"), &p);
            reads_back(&format!("{name} {how}, u"), &reversed(&p, ParamAxis::U));
        }
    }
}

/// The two rigid motions of the tests below: a turn, then a shift. Neither they nor their
/// composite is exact in floating point.
fn turn_and_shift() -> (Affine, Affine) {
    (
        Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0), 0.3).unwrap(),
        Affine::translation(Vec3::new(0.1, 0.7, -3.3)),
    )
}

/// A wall moved twice, or three times, is the wall moved once by the composite, to the bit
/// (its unplaced net mapped once, not a mapped net mapped again; row PF7730), so it reads
/// back; the bound grows by one map's norm however many moves there were.
#[test]
fn a_wall_placed_twice_reads_back() {
    let (a, b) = turn_and_shift();
    for (name, s) in surfaces() {
        let twice = placed(&placed(&s, &a), &b);
        assert_eq!(twice, placed(&s, &(b * a)), "{name}");
        reads_back(name, &twice);
        let thrice = placed(&twice, &a);
        reads_back(&format!("{name}, three times"), &thrice);
        let (first, last) = (procedural(&s).bound(), procedural(&thrice).bound());
        assert!(last <= 2.0 * first + 1e-12, "{name}: {first} to {last}");
    }
}

/// A wall moved, saved and read back moves again as the wall that was never saved does, to
/// the bit.
#[test]
fn a_placed_wall_read_back_moves_again_as_if_never_saved() {
    let (a, b) = turn_and_shift();
    for (name, s) in surfaces() {
        let once = placed(&s, &a);
        let read: Surface = from_bin(&bin(&once)).unwrap();
        let twice = placed(&read, &b);
        assert_eq!(twice, placed(&once, &b), "{name}");
        reads_back(name, &twice);
    }
}

/// The unplaced wall a moved one keeps is reversed with it: a wall reversed before, between
/// or after its moves (a reader reverses last, after the move), saved between them or not,
/// reads back to the bit.
#[test]
fn a_reversed_wall_placed_twice_reads_back() {
    let (a, b) = turn_and_shift();
    let axes: [&[ParamAxis]; 3] = [
        &[ParamAxis::U],
        &[ParamAxis::V],
        &[ParamAxis::U, ParamAxis::V],
    ];
    for (name, s) in surfaces() {
        for flips in axes {
            let turned = |s: &Surface| flips.iter().fold(s.clone(), |s, &x| reversed(&s, x));
            let after = turned(&placed(&placed(&s, &a), &b));
            for (how, once) in [
                ("before", placed(&turned(&s), &a)),
                ("between", turned(&placed(&s, &a))),
            ] {
                let what = format!("{name} {flips:?} {how}");
                let twice = placed(&once, &b);
                assert_eq!(twice, after, "{what}");
                reads_back(&what, &twice);
                let read: Surface = from_bin(&bin(&once)).unwrap();
                assert_eq!(placed(&read, &b), twice, "{what}, saved");
            }
        }
    }
}

/// Moves that come back to where the wall was made give the wall that was never moved, its
/// bound too: the record states no placement for it.
#[test]
fn a_wall_moved_there_and_back_is_the_wall() {
    let there = Affine::translation(Vec3::new(4.0, -2.0, 8.0));
    let back = Affine::translation(Vec3::new(-4.0, 2.0, -8.0));
    for (name, s) in surfaces() {
        let p = placed(&placed(&s, &there), &back);
        assert_eq!(p, s, "{name}");
        reads_back(name, &p);
    }
}

/// A moved wall run on past its range is the wall run on and then moved, to the bit, and
/// reads back; so it does moved again.
#[test]
fn a_placed_wall_run_on_reads_back() {
    let (a, b) = turn_and_shift();
    let mut run = 0;
    for (name, s) in surfaces() {
        let d = procedural(&s).net().domain();
        let (lo, hi) = (d.min(), d.max());
        let taller = Extent2d::from_bounds(lo.x, lo.y - 0.5, hi.x, hi.y + 0.5).unwrap();
        let wider = Extent2d::from_bounds(lo.x, lo.y, hi.x + 0.1 * (hi.x - lo.x), hi.y).unwrap();
        for (how, to) in [("taller", taller), ("wider", wider)] {
            // a whole turn does not run on past itself
            let Ok(want) = extend(&s, to) else {
                assert_eq!((name, how), ("ellipse whole turn", "wider"));
                continue;
            };
            let got = extend(&placed(&s, &a), to).unwrap().surface;
            assert_eq!(got, placed(&want.surface, &a), "{name} {how}");
            reads_back(&format!("{name} {how}"), &got);
            reads_back(&format!("{name} {how}, moved"), &placed(&got, &b));
            run += 1;
        }
    }
    assert_eq!(run, 7);
}

/// The text record with one field changed, `from` to `to` (each once in the record).
fn edited(text: &str, from: &str, to: &str) -> String {
    assert_eq!(text.matches(from).count(), 1, "{from} in {text}");
    text.replacen(from, to, 1)
}

fn not_canonical(text: &str) {
    let e = from_txt::<Surface>(text).unwrap_err();
    assert!(
        matches!(
            e.cause,
            ReadCause::NonCanonical {
                record: "draft_wall"
            }
        ),
        "{e:?}"
    );
}

/// The writer states no placement for an unplaced wall; a record that states the identity
/// is not the writer's.
#[test]
fn the_identity_stated_as_a_placement_is_not_canonical() {
    let t = txt(&surfaces()[0].1);
    let (head, tail) = t.rsplit_once("false").unwrap();
    not_canonical(&format!("{head}true 1 0 0 0 1 0 0 0 1 0 0 0{tail}"));
}

/// Every record that reads is the writer's: each wall's record with its reversals restated
/// either is refused as not canonical (an earlier choice of reversals reaches the face it
/// reads as) or reads as a face the writer writes as that same record.
#[test]
fn every_record_that_reads_is_the_writers() {
    let states = ["false false", "true false", "false true", "true true"];
    for (name, s) in surfaces() {
        let t = txt(&s);
        let made = states.iter().find(|f| t.contains(*f)).unwrap();
        for f in states.iter().filter(|f| *f != made) {
            let restated = edited(&t, made, f);
            match from_txt::<Surface>(&restated) {
                Ok(back) => assert_eq!(txt(&back), restated, "{name} {f}"),
                Err(e) => assert!(
                    matches!(
                        e.cause,
                        ReadCause::NonCanonical {
                            record: "draft_wall"
                        }
                    ),
                    "{name} {f}: {e:?}"
                ),
            }
        }
    }
}

/// A direction not unit to the bit is not the writer's.
#[test]
fn a_direction_not_unit_is_not_canonical() {
    let s = &surfaces()[0].1;
    let t = txt(s);
    not_canonical(&edited(&t, " 0 0 1 ", " 0 0 2 "));
}

/// A wall moved once, as a file written before a second move kept the unplaced wall (row
/// PF7730) holds it, reads as the bits it read as then: its net and its bound.
#[test]
fn a_wall_moved_once_in_an_older_file_reads_the_same_bits() {
    let text = "draft_wall\nfalse false line 1 2 0 3 -1 0\n0 1.5 0 0 1 0.1 0 6 0.1 true \
                0.7817735498000054 0.5987809664091595 -0.17404445150366538 \
                -0.5536306663677812 0.794942387312074 0.24811224498550477 \
                0.2869202016071109 -0.0976112448475774 0.9529684374568976 \
                -1.0324949833391233 -0.9600905693612227 0.6937847227462262\n";
    let points = [
        [-1.35798276627468, 1.2285751716720843, 1.0159647612135703],
        [0.1967374453955557, 1.2090075424444242, 6.841980738818717],
        [0.09149289160921792, 1.729275427629786, 0.6308419614653198],
        [1.6462131032794536, 1.7097077984021247, 6.456857939070464],
        [1.540968549493118, 2.22997568358749, 0.24571916171706915],
        [3.0956887611633546, 2.210408054359829, 6.07173513932222],
        [2.990444207377015, 2.730675939545191, -0.139403638031181],
        [4.545164419047252, 2.71110831031753, 5.6866123395739665],
    ];
    let s: Surface = from_txt(text).unwrap();
    assert_eq!(procedural(&s).net().points().points(), points);
    assert_eq!(procedural(&s).bound(), 4.3509669366404924e-13);
    assert_eq!(txt(&s), text);
}
