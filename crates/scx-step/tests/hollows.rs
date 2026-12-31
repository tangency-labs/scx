// Written for solidcorex. Apache-2.0.
//! SolidCraft #42564: a hollow written as a closed shell of a surface model. Every file
//! here is one `SHELL_BASED_SURFACE_MODEL` of closed shells, each the skin of a made body written
//! with its faces out or, `inward`, into the space it encloses. Every volume and area is the
//! closed form of the shapes.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{
    Became, BuildError, Built, ClosedModels, HollowDoubt, Import, ImportWarning, Note, Numbering,
    ReadOptions, SolidOrSheet, import,
};
use scx_surface::Surface;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The box between two corners.
fn block(low: [f64; 3], high: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|k| mm(high[k] - low[k]));
    let doc = Document::default();
    scx_make::block(&at(low), size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The box from `low` to `high` along every axis.
fn cube(low: f64, high: f64) -> Brep {
    block([low; 3], [high; 3])
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    let doc = Document::default();
    scx_make::sphere(&at(o), mm(r), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A prism `w` wide from `o` along x, `deep` along z, `h` high with a lid that bulges `rise * 3 / 4`
/// above that along a cubic: its wall is a spline's, `w (h + rise / 2) deep` its volume.
fn bulged(o: [f64; 3], w: f64, h: f64, rise: f64, deep: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segments = vec![
        Segment::line(p(0.0, 0.0), p(w, 0.0)),
        Segment::line(p(w, 0.0), p(w, h)),
        Segment::Cubic {
            start: p(w, h),
            c1: p(w * 2.0 / 3.0, h + rise),
            c2: p(w / 3.0, h + rise),
            end: p(0.0, h),
        },
        Segment::line(p(0.0, h), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(deep));
    scx_make::extrude(&region, &at(o), span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn write(body: &Brep) -> String {
    let opts = WriteOptions::default();
    run(|cx| write_bodies("part", &[Body::new("B", body)], &opts, cx))
        .unwrap()
        .into_parts()
        .0
        .text
}

/// The entities of `text`, by number.
fn entities(text: &str) -> BTreeMap<u64, String> {
    let data = text.split("DATA;").nth(1).unwrap();
    data.split(';')
        .filter_map(|l| {
            let (id, e) = l.trim().strip_prefix('#')?.split_once('=')?;
            Some((id.parse().ok()?, e.trim().to_owned()))
        })
        .collect()
}

/// `e` with each number it refers to put through `f`.
fn renumbered(e: &str, mut f: impl FnMut(u64) -> u64) -> String {
    let mut out = String::new();
    let mut rest = e;
    while let Some(k) = rest.find('#') {
        let digits: String = rest[k + 1..]
            .chars()
            .take_while(char::is_ascii_digit)
            .collect();
        out += &rest[..=k];
        out += &f(digits.parse().unwrap()).to_string();
        rest = &rest[k + 1 + digits.len()..];
    }
    out + rest
}

/// The number of shell `k`'s `CLOSED_SHELL` is `1000000 (k + 1)`, and its faces follow in the
/// order of their numbers.
const STEP: u64 = 1_000_000;

/// A file of one surface model of the skins of `shells`, each inward where its flag says, then the
/// open shells of `sheets`, each a face of a made body.
fn file(shells: &[(&Brep, bool)], sheets: &[&Brep]) -> String {
    let mut data = String::new();
    let mut listed = Vec::new();
    let all = shells.iter().map(|&(b, inward)| (b, inward, false));
    let all = all.chain(sheets.iter().map(|&b| (b, false, true)));
    for (k, (body, inward, open)) in all.enumerate() {
        let base = STEP * (k as u64 + 1);
        let of = entities(&write(body));
        let (&skin, _) = of
            .iter()
            .find(|(_, e)| e.starts_with("CLOSED_SHELL("))
            .unwrap();
        let mut todo = vec![skin];
        let mut done = BTreeSet::new();
        while let Some(id) = todo.pop() {
            if !done.insert(id) {
                continue;
            }
            let mut e = renumbered(&of[&id], |r| {
                todo.push(r);
                base + r
            });
            if id == skin && open {
                let first = e.split(['(', ')', ',']).find(|w| w.starts_with('#'));
                e = format!("OPEN_SHELL('',({}))", first.unwrap());
            }
            data += &format!("#{}={e};\n", base + id);
        }
        if inward {
            data += &format!(
                "#{base}=ORIENTED_CLOSED_SHELL('',*,#{},.F.);\n",
                base + skin
            );
            listed.push(format!("#{base}"));
        } else {
            listed.push(format!("#{}", base + skin));
        }
    }
    format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
         FILE_NAME('t','',(''),(''),'','other','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));ENDSEC;\nDATA;\n\
         #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
         #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
         #3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-5),#1,'distance_accuracy_value','');\n\
         #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#3))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2))REPRESENTATION_CONTEXT('',''));\n\
         #5=SHELL_BASED_SURFACE_MODEL('P',({}));\n\
         #6=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#5),#4);\n{data}ENDSEC;\n\
         END-ISO-10303-21;\n",
        listed.join(",")
    )
}

fn imported(text: &str, opts: &ReadOptions) -> Import {
    let ex = scx_p21::parse(text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    run(|cx| import(&ex, opts, cx)).unwrap()
}

/// The one body of the model of `shells`, sound by the import check.
fn read(shells: &[(&Brep, bool)]) -> Built {
    let mut imp = imported(&file(shells, &[]), &ReadOptions::default());
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built.remove(0)
}

fn measured(b: &Brep) -> (f64, f64) {
    run(|cx| {
        let accuracy = RelAccuracy::new(1e-10).unwrap();
        let mut budget = cx.budget();
        let v = volume(b, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
        let a = area(b, accuracy, cx.scratch, &mut budget, cx.stop).unwrap();
        (v.value, a.value)
    })
}

#[track_caller]
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} vs {b}");
}

#[track_caller]
fn sound(b: &Brep) {
    let f = run(|cx| check(b, cx, Scope::Full)).unwrap();
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    let mut budget = scx_num::budget::Budget::unlimited();
    let placed = run(|cx| scx_check::shells_placed(b, &mut budget, cx)).unwrap();
    assert_eq!(placed, scx_check::Placed::Well);
}

/// Which of the model's shells a shell of `b` is, by the file's numbers of its faces.
fn shell_of(b: &Built, s: scx_brep::Shell<'_>) -> usize {
    let of: BTreeSet<u64> = s
        .faces()
        .map(|(f, _)| b.faces.iter().find(|x| x.1 == f.id()).unwrap().0 / STEP - 1)
        .collect();
    assert_eq!(of.len(), 1);
    *of.first().unwrap() as usize
}

/// The regions of `b` in order: the model's shells each has, in the order of the body's shells, and
/// whether it is empty.
fn regions(b: &Built) -> Vec<(Vec<usize>, bool)> {
    b.body
        .regions()
        .map(|r| {
            let of = r.shells().map(|s| shell_of(b, s)).collect();
            (of, !r.is_solid())
        })
        .collect()
}

/// The model's shells each note of a shell left as read names, and why.
fn told(b: &Built) -> Vec<(usize, Option<usize>, HollowDoubt)> {
    let shell = |e: u64| (e / STEP) as usize - 1;
    b.notes
        .iter()
        .filter_map(|n| match *n {
            Note::ClosedShellWithin {
                shell: s,
                around,
                why,
            } => Some((shell(s), around.map(shell), why)),
            _ => None,
        })
        .collect()
}

/// `shells` read as solids with hollows, `volume` and `area` in all, sound, with nothing to say.
#[track_caller]
fn hollowed(shells: &[(&Brep, bool)], volume: f64, area: f64) -> Built {
    let b = read(shells);
    assert_eq!(told(&b), []);
    sound(&b.body);
    let (v, a) = measured(&b.body);
    close(v, volume);
    close(a, area);
    b
}

/// The issue: a cube of 20 with a hollow of 3 x 3 x 5, 8000 - 45, either shell first. It was 8045.
/// The hollow is the last of the body's shells, and every face keeps its place in the file.
#[test]
fn a_hollow_in_a_surface_model_is_void() {
    let (outer, hollow) = (cube(0.0, 20.0), block([3.0; 3], [6.0, 6.0, 8.0]));
    for first in [true, false] {
        let shells = if first {
            [(&outer, false), (&hollow, true)]
        } else {
            [(&hollow, true), (&outer, false)]
        };
        let (o, h) = if first { (0, 1) } else { (1, 0) };
        let b = hollowed(&shells, 7955.0, 2478.0);
        assert!(b.notes.is_empty(), "{:?}", b.notes);
        assert_eq!(b.kind, SolidOrSheet::Solid);
        assert_eq!(
            regions(&b),
            [(vec![o], true), (vec![o, h], false), (vec![h], true)]
        );
        // Faces in the order of the file's shells.
        let of: Vec<u64> = b
            .body
            .faces()
            .map(|f| b.faces.iter().find(|x| x.1 == f.id()).unwrap().0 / STEP)
            .collect();
        assert!(of.is_sorted() && of.len() == 12, "{of:?}");
        // A wall of 1 inside the skin and round the hollow: 8000 - 18^3 and 5 x 5 x 7 - 45.
        let shelled = run(|cx| shell(&b.body, &[], mm(-1.0), Join::Extend, cx)).unwrap();
        close(measured(&shelled.body).0, 2298.0);
    }
}

/// A cube of 30 with a hollow of 4 x 4 x 6 off its middle, 27000 - 96, either shell first. It was
/// 27096, and the Full check found a shell misplaced.
#[test]
fn a_hollow_off_the_middle_of_a_larger_cube_is_void() {
    let (outer, hollow) = (cube(0.0, 30.0), block([5.0, 7.0, 9.0], [9.0, 11.0, 15.0]));
    let skins = 5400.0 + 2.0 * 16.0 + 4.0 * 24.0;
    for shells in [
        [(&outer, false), (&hollow, true)],
        [(&hollow, true), (&outer, false)],
    ] {
        let b = hollowed(&shells, 26904.0, skins);
        assert!(b.notes.is_empty(), "{:?}", b.notes);
    }
}

/// What is read is written as a solid with voids and read back the same.
#[test]
fn a_body_with_hollows_read_from_a_surface_model_goes_round() {
    let nested = [0.0, 4.0, 6.0, 8.0].map(|low| cube(low, 20.0 - low));
    let ways = [false, true, false, true];
    let shells: Vec<_> = nested.iter().zip(ways).collect();
    let b = hollowed(&shells, 6720.0, 6.0 * (400.0 + 144.0 + 64.0 + 16.0));
    let text = write(&b.body);
    assert_eq!(text.matches("BREP_WITH_VOIDS(").count(), 2, "{text}");
    assert!(!text.contains("SHELL_BASED_SURFACE_MODEL"));
    let imp = imported(&text, &ReadOptions::default());
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let back: f64 = imp.built.iter().map(|b| measured(&b.body).0).sum();
    close(back, 6720.0);
    for b in &imp.built {
        assert!(b.notes.is_empty(), "{:?}", b.notes);
        sound(&b.body);
    }
}

/// Two hollows in one cube, and two cubes with a hollow each, in every order of the file.
#[test]
fn each_hollow_is_its_own_solids() {
    let (outer, a, c) = (cube(0.0, 20.0), cube(2.0, 6.0), cube(12.0, 17.0));
    let of = [(&outer, false), (&a, true), (&c, true)];
    for o in [[0, 1, 2], [1, 0, 2], [2, 1, 0]] {
        let b = hollowed(
            &o.map(|k| of[k]),
            8000.0 - 64.0 - 125.0,
            2400.0 + 96.0 + 150.0,
        );
        assert_eq!(b.body.regions().filter(|r| r.is_solid()).count(), 1);
    }
    let (other, in_other) = (cube(30.0, 40.0), cube(33.0, 35.0));
    let of = [
        (&outer, false),
        (&a, true),
        (&other, false),
        (&in_other, true),
    ];
    for o in [[0, 1, 2, 3], [0, 2, 1, 3], [3, 2, 1, 0], [1, 3, 0, 2]] {
        let shells = o.map(|k| of[k]);
        let b = hollowed(
            &shells,
            8000.0 - 64.0 + 1000.0 - 8.0,
            2400.0 + 96.0 + 600.0 + 24.0,
        );
        let place = |k: usize| o.iter().position(|&x| x == k).unwrap();
        for (solid, hollow) in [(0, 1), (2, 3)] {
            let mut want = vec![place(solid), place(hollow)];
            want.sort_unstable();
            let has = |(mut s, empty): (Vec<usize>, bool)| {
                s.sort_unstable();
                !empty && s == want
            };
            assert!(regions(&b).into_iter().any(has), "{o:?}");
        }
    }
}

/// The pin's nested boxes: a solid loose in a hollow, itself with a hollow, 8000 - 1728 + 512 - 64,
/// in order and the other way round. The space between the two solids is one region. A loose solid
/// written inside out is turned and stays one.
#[test]
fn a_solid_loose_in_a_hollow_stays_a_solid() {
    let nested = [0.0, 4.0, 6.0, 8.0].map(|low| cube(low, 20.0 - low));
    let of = |k: usize| (&nested[k], k % 2 == 1);
    let skins = 6.0 * (400.0 + 144.0 + 64.0 + 16.0);
    let b = hollowed(&[0, 1, 2, 3].map(of), 6720.0, skins);
    let want = [
        (vec![0], true),
        (vec![0, 1], false),
        (vec![2, 3], false),
        (vec![2, 1], true),
        (vec![3], true),
    ];
    assert_eq!(regions(&b), want);
    hollowed(&[3, 2, 1, 0].map(of), 6720.0, skins);
    let b = hollowed(
        &[of(0), of(1), (&nested[2], true)],
        8000.0 - 1728.0 + 512.0,
        6.0 * (400.0 + 144.0 + 64.0),
    );
    assert_eq!(b.notes.len(), 1, "{:?}", b.notes);
    assert!(matches!(b.notes[0], Note::TurnedShell { .. }));
}

/// Shells that are no hollow stay the solids they are read as: beside each other, whichever way
/// they face, without a word on it; in or across each other, each named with what kept it.
#[test]
fn shells_that_do_not_tell_stay_solids_and_are_named() {
    use HollowDoubt::{AroundFacesInward, AroundUntold, FacesOutward, Meets};
    let outer = cube(0.0, 20.0);
    let inner = cube(5.0, 10.0);
    for inward in [false, true] {
        let far = cube(30.0, 40.0);
        let b = hollowed(&[(&outer, false), (&far, inward)], 9000.0, 3000.0);
        assert_eq!(b.notes.len(), usize::from(inward));
    }
    let around = cube(-5.0, 25.0);
    let on_wall = block([0.0, 5.0, 5.0], [5.0, 10.0, 10.0]);
    let across = block([15.0, 5.0, 5.0], [25.0, 10.0, 10.0]);
    let core = cube(6.0, 9.0);
    type Case<'a> = (
        &'a str,
        Vec<(&'a Brep, bool)>,
        f64,
        Vec<(usize, Option<usize>, HollowDoubt)>,
    );
    let cases: Vec<Case<'_>> = vec![
        (
            "inside, facing out",
            vec![(&outer, false), (&inner, false)],
            8125.0,
            vec![(1, Some(0), FacesOutward)],
        ),
        (
            "both facing in",
            vec![(&outer, true), (&inner, true)],
            8125.0,
            vec![(1, Some(0), AroundFacesInward)],
        ),
        (
            "around, inside out",
            vec![(&outer, false), (&around, true)],
            8000.0 + 27000.0,
            vec![(0, Some(1), FacesOutward)],
        ),
        (
            "on the wall",
            vec![(&outer, false), (&on_wall, true)],
            8125.0,
            vec![(1, Some(0), Meets)],
        ),
        (
            "a hollow in what is no hollow",
            vec![(&outer, false), (&inner, false), (&core, true)],
            8000.0 + 125.0 + 27.0,
            vec![(1, Some(0), FacesOutward), (2, Some(1), AroundUntold)],
        ),
    ];
    for (what, shells, v, want) in cases {
        let b = read(&shells);
        assert_eq!(told(&b), want, "{what}");
        close(measured(&b.body).0, v);
        assert!(
            b.body.regions().filter(|r| !r.is_solid()).count() == 1,
            "{what}"
        );
    }
    let b = read(&[(&outer, false), (&across, true)]);
    close(measured(&b.body).0, 8250.0);
    assert_eq!(told(&b), [(1, Some(0), Meets)]);
}

/// Two hollows that share a wall's plane, an edge or a corner are each a hollow of the cube; two
/// that cross are not: 125 of each would be taken twice.
#[test]
fn hollows_that_touch_are_hollows_and_hollows_that_cross_are_named() {
    let (outer, a) = (cube(0.0, 20.0), cube(5.0, 10.0));
    let crossing = cube(8.0, 13.0);
    let b = read(&[(&outer, false), (&a, true), (&crossing, true)]);
    close(measured(&b.body).0, 8250.0);
    let meets = HollowDoubt::Meets;
    assert_eq!(told(&b), [(1, Some(2), meets), (2, Some(1), meets)]);
    for (what, other) in [
        ("a wall", block([10.0, 5.0, 5.0], [15.0, 10.0, 10.0])),
        ("an edge", block([10.0, 10.0, 5.0], [15.0, 15.0, 10.0])),
        ("a corner", cube(10.0, 15.0)),
    ] {
        let b = read(&[(&outer, false), (&a, true), (&other, true)]);
        assert_eq!(told(&b), [], "{what}");
        close(measured(&b.body).0, 7750.0);
    }
}

/// `shells` read in the order given and in the other, `volume` in all, each time with the notes
/// `want`, by the places in the order given.
#[track_caller]
fn left(shells: &[(&Brep, bool)], volume: f64, want: &[(usize, Option<usize>, HollowDoubt)]) {
    let n = shells.len();
    for back in [false, true] {
        let place = |k: usize| if back { n - 1 - k } else { k };
        let list: Vec<_> = (0..n).map(|k| shells[place(k)]).collect();
        let b = read(&list);
        close(measured(&b.body).0, volume);
        let mut told: Vec<_> = told(&b)
            .into_iter()
            .map(|(s, around, why)| (place(s), around.map(place), why))
            .collect();
        told.sort_by_key(|t| t.0);
        assert_eq!(told, want, "back: {back}");
    }
}

/// Boxes written inside out that share a wall, in no other shell: solids beside each other, without
/// a word on where they lie.
#[test]
fn solids_written_inside_out_that_touch_are_solids() {
    let row: Vec<Brep> = (0..4)
        .map(|k| f64::from(k) * 5.0)
        .map(|x| block([x, 0.0, 0.0], [x + 5.0, 5.0, 5.0]))
        .collect();
    let shells: Vec<_> = row.iter().map(|b| (b, true)).collect();
    left(&shells, 500.0, &[]);
}

/// Two shells that face inward and cross, 7 and 4 wide in a cube of 20, the smaller at each corner
/// of the larger: 2 x 2 x 2 is in both. Neither is taken away, wherever the one's points lie in the
/// other, 8000 + 343 + 64. One of the two was, for 7721 or 8279.
#[test]
fn neither_of_two_hollows_that_cross_is_one() {
    let (outer, a) = (cube(0.0, 20.0), cube(5.0, 12.0));
    let meets = HollowDoubt::Meets;
    for k in 0..8 {
        let low = [k & 1, k >> 1 & 1, k >> 2].map(|high| if high == 0 { 3.0 } else { 10.0 });
        let b = block(low, low.map(|x| x + 4.0));
        let want = [(1, Some(2), meets), (2, Some(1), meets)];
        left(&[(&outer, false), (&a, true), (&b, true)], 8407.0, &want);
    }
    // One through the other from side to side, no corner of either in the other, and one that runs
    // into a solid loose in no hollow.
    let bar = block([3.0, 7.0, 7.0], [15.0, 9.0, 9.0]);
    let want = [(1, Some(2), meets), (2, Some(1), meets)];
    let v = 8000.0 + 343.0 + 48.0;
    left(&[(&outer, false), (&a, true), (&bar, true)], v, &want);
}

/// What rests on a hollow that another crosses is not placed by it: a solid in it and that one's
/// hollow stay solids too, all named. Clear of each other the same shells are hollows.
#[test]
fn what_lies_in_a_hollow_that_is_crossed_is_named() {
    use HollowDoubt::{AroundUntold, FacesOutward, Meets};
    let (outer, a, loose) = (cube(0.0, 20.0), cube(2.0, 14.0), cube(4.0, 10.0));
    let (core, crossing, clear) = (cube(6.0, 8.0), cube(13.0, 18.0), cube(15.0, 18.0));
    let with = |b| {
        [
            (&outer, false),
            (&a, true),
            (&loose, false),
            (&core, true),
            (b, true),
        ]
    };
    let want = [
        (1, Some(4), Meets),
        (2, Some(1), AroundUntold),
        (3, Some(2), AroundUntold),
        (4, Some(1), Meets),
    ];
    left(
        &with(&crossing),
        8000.0 + 1728.0 + 216.0 + 8.0 + 125.0,
        &want,
    );
    left(&with(&clear), 8000.0 - 1728.0 + 216.0 - 8.0 - 27.0, &[]);
    // A solid through the hollow's wall: the hollow is none, and the solid lies in the cube.
    let through = cube(10.0, 15.0);
    let shells = [(&outer, false), (&a, true), (&through, false)];
    let want = [(1, Some(2), Meets), (2, Some(0), FacesOutward)];
    left(&shells, 8000.0 + 1728.0 + 125.0, &want);
}

/// Two solids that run into each other are read as they are, and the hollow of one is its hollow.
#[test]
fn a_solid_that_another_runs_into_keeps_its_hollow() {
    let (outer, other, hollow) = (cube(0.0, 20.0), cube(15.0, 25.0), cube(3.0, 6.0));
    for of in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
        let shells = [(&outer, false), (&other, false), (&hollow, true)];
        let b = read(&of.map(|k| shells[k]));
        close(measured(&b.body).0, 8000.0 + 1000.0 - 27.0);
        for (s, around, why) in told(&b) {
            assert!(of[s] != 2 && of[around.unwrap()] != 2);
            assert_eq!(why, HollowDoubt::Meets);
        }
    }
}

/// A cube beside the walls of a hole through another lies in no material, whichever way it faces:
/// 20 cubed less a hole of 9 x 9, and 7 cubed, two solids. A cube loose in a hollow is one too.
#[test]
fn a_part_in_a_hole_or_a_hollow_is_a_solid() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let square = |low: f64, high: f64| {
        let at = [p(low, low), p(high, low), p(high, high), p(low, high)];
        (0..4)
            .map(|k| Segment::line(at[k], at[(k + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let doc = Document::default();
    let region = Region::new(square(0.0, 20.0), vec![square(4.0, 13.0)], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(20.0));
    let bored = scx_make::extrude(&region, &at([0.0; 3]), span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (outer, a, part) = (cube(0.0, 20.0), cube(5.0, 12.0), cube(7.0, 10.0));
    for inward in [false, true] {
        for back in [false, true] {
            let mut shells = vec![(&bored, false), (&a, inward)];
            let mut loose = vec![(&outer, false), (&a, true), (&part, inward)];
            if back {
                shells.reverse();
                loose.reverse();
            }
            let skins = 800.0 - 162.0 + 4.0 * 9.0 * 20.0 + 1600.0 + 6.0 * 49.0;
            let b = hollowed(&shells, 6723.0, skins);
            assert_eq!(b.body.regions().filter(|r| r.is_solid()).count(), 2);
            assert_eq!(b.notes.len(), usize::from(inward));
            let b = hollowed(&loose, 7684.0, 6.0 * (400.0 + 49.0 + 9.0));
            assert_eq!(b.body.regions().filter(|r| r.is_solid()).count(), 2);
        }
    }
}

/// Round and free-form shells, where no corner tells: a ball in a ball off its middle, a can and a
/// ball in a cube, and spline walls within each other.
#[test]
fn round_and_free_form_hollows_are_void() {
    let doc = Document::default();
    let of_ball = |r: f64| (4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r);
    let (big, small) = (ball([0.0; 3], 10.0), ball([-0.6, 0.7, -0.4], 3.0));
    let ((v1, a1), (v2, a2)) = (of_ball(10.0), of_ball(3.0));
    hollowed(&[(&big, false), (&small, true)], v1 - v2, a1 + a2);
    hollowed(&[(&small, true), (&big, false)], v1 - v2, a1 + a2);
    let outer = cube(-10.0, 10.0);
    hollowed(&[(&outer, false), (&small, true)], 8000.0 - v2, 2400.0 + a2);
    let mut plain = PlainCx::new();
    let can = scx_make::cylinder(&at([1.0, 2.0, -4.0]), mm(3.0), mm(8.0), &mut plain.cx(&doc))
        .unwrap()
        .body;
    hollowed(
        &[(&outer, false), (&can, true)],
        8000.0 - 72.0 * PI,
        2400.0 + 66.0 * PI,
    );
    let cone = scx_make::cone(
        &at([1.0, 2.0, -4.0]),
        [mm(3.0), mm(0.0)],
        mm(4.0),
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    hollowed(
        &[(&outer, false), (&cone, true)],
        8000.0 - 12.0 * PI,
        2400.0 + 24.0 * PI,
    );
    let (skin, core) = (
        bulged([0.0; 3], 20.0, 10.0, 6.0, 15.0),
        bulged([2.0, 2.0, 3.0], 16.0, 7.0, 6.0, 9.0),
    );
    let b = read(&[(&core, true), (&skin, false)]);
    assert!(
        b.body
            .faces()
            .any(|f| !matches!(f.surface(), Surface::Plane(_)))
    );
    assert_eq!(told(&b), []);
    sound(&b.body);
    close(measured(&b.body).0, 20.0 * 13.0 * 15.0 - 16.0 * 10.0 * 9.0);
}

/// A hollow twice the resolution from the solid's face is one. At half of it the wall is none, the
/// hollow meets the face and its note says so. (A wall of exactly the resolution is judged as the
/// Full check judges it.)
#[test]
fn a_hollow_under_a_thin_wall() {
    let outer = cube(0.0, 20.0);
    for (wall, is_one) in [(1e-3, true), (1e-4, true), (2e-5, true), (5e-6, false)] {
        let hollow = block([wall, 5.0, 5.0], [5.0, 10.0, 10.0]);
        let shells = [(&outer, false), (&hollow, true)];
        let space = 25.0 * (5.0 - wall);
        if is_one {
            hollowed(&shells, 8000.0 - space, 2400.0 + 50.0 + 20.0 * (5.0 - wall));
        } else {
            let b = read(&shells);
            assert_eq!(told(&b), [(1, Some(0), HollowDoubt::Meets)]);
            close(measured(&b.body).0, 8000.0 + space);
        }
    }
}

/// A model with an open shell too: each closed shell is a body of its own, and one warning for the
/// model says that where they lie was not looked at, whichever way they face. A `CLOSED_SHELL` that
/// has an opening is a sheet beside them, and the hollow is one.
#[test]
fn an_open_shell_beside_a_hollow() {
    let (outer, hollow) = (cube(0.0, 20.0), block([3.0; 3], [6.0, 6.0, 8.0]));
    let sheet = cube(30.0, 40.0);
    let apart = |imp: &Import| -> Vec<(u64, usize)> {
        let said = imp.read.report.warnings.iter();
        said.filter_map(|w| match w {
            ImportWarning::ClosedShellsApart { model, shells } => Some((*model, *shells)),
            _ => None,
        })
        .collect()
    };
    let read =
        |shells: &[_], sheets: &[&Brep]| imported(&file(shells, sheets), &ReadOptions::default());
    for inward in [false, true] {
        let imp = read(&[(&outer, false), (&hollow, inward)], &[&sheet, &sheet]);
        assert_eq!(imp.built.len(), 4);
        assert_eq!(apart(&imp), [(5, 2)]);
        assert!(imp.built.iter().all(|b| told(b).is_empty()));
    }
    assert_eq!(apart(&read(&[(&outer, false)], &[&sheet])), []);
    let shells = [(&outer, false), (&hollow, true)];
    assert_eq!(apart(&read(&shells, &[])), []);
    let text = file(&shells, &[&sheet]).replace("=OPEN_SHELL(", "=CLOSED_SHELL(");
    let imp = imported(&text, &ReadOptions::default());
    assert_eq!(imp.built.len(), 1);
    assert_eq!(told(&imp.built[0]), []);
    let b = &imp.built[0].body;
    let solid = b.regions().filter(|r| r.is_solid()).count();
    assert_eq!((solid, b.regions().count()), (1, 3));
}

/// Read as the surfaces they are, the same shells hold no material.
#[test]
fn closed_surfaces_have_no_hollows() {
    let (outer, hollow) = (cube(0.0, 20.0), cube(3.0, 6.0));
    let opts = ReadOptions::default().reading_closed_models(ClosedModels::Surfaces);
    let imp = imported(&file(&[(&outer, false), (&hollow, true)], &[]), &opts);
    assert_eq!(imp.built.len(), 1);
    assert!(imp.built[0].body.regions().all(|r| !r.is_solid()));
    assert_eq!(told(&imp.built[0]), []);
}

/// A thousand hollows in one cube, and a stop set before the build.
#[test]
fn a_thousand_hollows() {
    let outer = cube(0.0, 40.0);
    let small: Vec<Brep> = (0..1000)
        .map(|k| {
            let low = [k % 10, k / 10 % 10, k / 100].map(|i| 1.0 + 4.0 * f64::from(i));
            block(low, low.map(|x| x + 2.0))
        })
        .collect();
    let mut shells: Vec<_> = small.iter().map(|b| (b, true)).collect();
    shells.push((&outer, false));
    let b = read(&shells);
    assert_eq!(told(&b), []);
    close(measured(&b.body).0, 64000.0 - 8000.0);
    let ex = scx_p21::parse(&file(&[(&small[0], true), (&outer, false)], &[]))
        .unwrap()
        .exchange;
    let body = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .bodies
        .remove(0);
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        scx_step::build(&ex, &body, &mut cx),
        Err(BuildError::Cancelled)
    ));
}

fn cubed(x: f64) -> f64 {
    x * x * x
}

/// On any budget a build is refused, or right, or names the shells it did not place: ten boxes in
/// each other, every other one a hollow.
#[test]
fn a_short_budget_makes_no_silent_solid() {
    let nested: Vec<Brep> = (0..10)
        .map(|k| cube(f64::from(k), 40.0 - f64::from(k)))
        .collect();
    let shells: Vec<_> = nested
        .iter()
        .zip([false, true].into_iter().cycle())
        .collect();
    let right: f64 = (0..10)
        .map(|k| (if k % 2 == 0 { 1.0 } else { -1.0 }) * cubed(f64::from(40 - 2 * k)))
        .sum();
    let ex = scx_p21::parse(&file(&shells, &[])).unwrap().exchange;
    let body = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .bodies
        .remove(0);
    let (mut named, mut whole, mut limit) = (0, 0, 1000);
    while limit < 200_000 {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        if let Ok(b) = scx_step::build(&ex, &body, &mut cx) {
            if told(&b).is_empty() {
                close(measured(&b.body).0, right);
                whole += 1;
            } else {
                named += 1;
            }
        }
        limit += limit / 50;
    }
    assert!(named > 0 && whole > 0, "{named} {whole}");
}

/// Two combs of twenty teeth beside each other in a cube, turned so that the box of nearly every
/// face of one meets nearly every one of the other. They are its hollows; on a budget that ends in
/// the middle of that each shell not placed is named.
#[test]
fn hollows_whose_faces_boxes_all_meet() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let mut line = vec![p(39.0, 0.0), p(39.0, 102.0), p(38.0, 102.0)];
    for k in (0..19).rev() {
        let x = 2.0 * f64::from(k);
        line.extend([
            p(x + 2.0, 2.0),
            p(x + 1.0, 2.0),
            p(x + 1.0, 102.0),
            p(x, 102.0),
        ]);
    }
    line.push(p(0.0, 0.0));
    let doc = Document::default();
    let sides = (0..line.len()).map(|k| Segment::line(line[k], line[(k + 1) % line.len()]));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let turned = |along: f64| {
        let d = std::f64::consts::FRAC_1_SQRT_2;
        let o = Point3::new(along * d, along * d, 0.0);
        let f = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(d, d, 0.0)).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(3.0));
        scx_make::extrude(&region, &f, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let (a, b, outer) = (turned(0.0), turned(40.0), cube(-150.0, 150.0));
    let shells = [(&outer, false), (&a, true), (&b, true)];
    let comb = 3.0 * (39.0 * 2.0 + 20.0 * 100.0);
    let whole = cubed(300.0);
    let built = read(&shells);
    assert_eq!(told(&built), []);
    close(measured(&built.body).0, whole - 2.0 * comb);
    let ex = scx_p21::parse(&file(&shells, &[])).unwrap().exchange;
    let body = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .bodies
        .remove(0);
    let (mut named, mut limit) = (0, 1000);
    while limit < 2_000_000 {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        if let Ok(b) = scx_step::build(&ex, &body, &mut cx) {
            let mut left: Vec<usize> = told(&b).iter().map(|t| t.0).filter(|&s| s > 0).collect();
            left.sort_unstable();
            left.dedup();
            let v = whole + comb * (2.0 * left.len() as f64 - 2.0);
            close(measured(&b.body).0, v);
            named += usize::from(!left.is_empty());
        }
        limit += limit / 4;
    }
    assert!(named > 0);
}

/// The same under `Proofs::Sample`, as a caller builds that does not ask for proofs: boxes, a ball in
/// a ball and spline walls, either shell first.
#[test]
fn hollows_are_void_without_proofs_too() {
    let boxes = [cube(0.0, 20.0), block([3.0; 3], [6.0, 6.0, 8.0])];
    let balls = [ball([0.0; 3], 10.0), ball([-0.6, 0.7, -0.4], 3.0)];
    let splines = [
        bulged([0.0; 3], 20.0, 10.0, 6.0, 15.0),
        bulged([2.0, 2.0, 3.0], 16.0, 7.0, 6.0, 9.0),
    ];
    for ([outer, hollow], want) in [
        (&boxes, 7955.0),
        (&balls, 4.0 / 3.0 * PI * 973.0),
        (&splines, 3900.0 - 1440.0),
    ] {
        for shells in [
            [(outer, false), (hollow, true)],
            [(hollow, true), (outer, false)],
        ] {
            let ex = scx_p21::parse(&file(&shells, &[])).unwrap().exchange;
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_proofs(Proofs::Sample);
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let imp = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
            assert_eq!(imp.built.len(), 1, "{:?}", imp.unbuilt);
            assert_eq!(told(&imp.built[0]), []);
            close(measured(&imp.built[0].body).0, want);
            sound(&imp.built[0].body);
        }
    }
}

/// A file of a solid, the skin of `outer`, that lists the skins of `voids` as its voids, each facing
/// the solid's material where its flag says, `outer` its own space.
fn voids_file(outer: (&Brep, bool), voids: &[(&Brep, bool)]) -> String {
    let mut shells = vec![outer];
    shells.extend(voids);
    let text = file(&shells, &[]);
    let at = text.find("SHELL_BASED_SURFACE_MODEL('P',(").unwrap();
    let list = &text[at + "SHELL_BASED_SURFACE_MODEL('P',(".len()..];
    let list = &list[..list.find(')').unwrap()];
    let (first, rest) = list.split_once(',').unwrap();
    text.replace(
        &format!("SHELL_BASED_SURFACE_MODEL('P',({list}))"),
        &format!("BREP_WITH_VOIDS('P',{first},({rest}))"),
    )
    .replace(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
    )
}

/// The one body of [`voids_file`], `outer` with its faces out.
fn with_voids(outer: &Brep, voids: &[(&Brep, bool)]) -> Built {
    let text = voids_file((outer, false), voids);
    let mut imp = imported(&text, &ReadOptions::default());
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built.remove(0)
}

/// The number in the file of the closed shell that is the skin of `body`, the `k`th written.
fn skin(k: u64, body: &Brep) -> u64 {
    let of = entities(&write(body));
    let skin = of.iter().find(|(_, e)| e.starts_with("CLOSED_SHELL("));
    STEP * (k + 1) + skin.unwrap().0
}

/// A cube of 10 with a void of 2 x 2 x 2 beside it, to either side, was 992 without a word. The void
/// is no hollow of it: 1000, the void named, and nothing of it left.
#[test]
fn a_void_outside_its_solid_is_left_out() {
    let cube = cube(0.0, 10.0);
    for x in [24.0, -26.0] {
        let away = block([x, 4.0, 4.0], [x + 2.0, 6.0, 6.0]);
        for faces_material in [true, false] {
            let b = with_voids(&cube, &[(&away, faces_material)]);
            let [Note::OutsideVoidLeftOut { .. }] = b.notes[..] else {
                panic!("{:?}", b.notes);
            };
            sound(&b.body);
            close(measured(&b.body).0, 1000.0);
            let of = &b.body;
            assert_eq!((of.regions().len(), of.shells().len()), (2, 2));
            assert_eq!(
                (of.faces().len(), of.edges().len(), of.vertices().len()),
                (6, 12, 8)
            );
            assert_eq!((b.faces.len(), b.edges.len(), b.vertices.len()), (6, 12, 8));
        }
    }
}

/// Of a void inside and one outside, in either order, the one inside is a hollow: 992.
#[test]
fn a_void_inside_stays_where_another_is_left_out() {
    let (inside, away) = (cube(4.0, 6.0), ball([30.0, 5.0, 5.0], 1.0));
    for first in [true, false] {
        let mut voids = [(&inside, true), (&away, true)];
        if !first {
            voids.reverse();
        }
        let b = with_voids(&cube(0.0, 10.0), &voids);
        let shell = skin(if first { 2 } else { 1 }, &away);
        assert_eq!(b.notes, [Note::OutsideVoidLeftOut { shell }]);
        sound(&b.body);
        close(measured(&b.body).0, 992.0);
    }
}

/// A void in the open middle of a frame is outside it, though its box is inside the frame's.
#[test]
fn a_void_in_the_open_of_its_solid_is_left_out() {
    let doc = Document::default();
    let square = |r: f64| {
        let c = [(-r, -r), (r, -r), (r, r), (-r, r)].map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|k| Segment::line(c[k], c[(k + 1) % 4]))
            .collect()
    };
    let frame = Region::new(square(10.0), vec![square(5.0)], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    let frame = scx_make::extrude(&frame, &at([0.0; 3]), span, &mut PlainCx::new().cx(&doc));
    let frame = frame.unwrap().body;
    let void = block([-1.0, -1.0, 4.0], [1.0, 1.0, 6.0]);
    let b = with_voids(&frame, &[(&void, true)]);
    let shell = skin(1, &void);
    assert_eq!(b.notes, [Note::OutsideVoidLeftOut { shell }]);
    sound(&b.body);
    close(measured(&b.body).0, 3000.0);
}

/// A void that crosses the wall, that touches it from either side, or that holds the solid is kept
/// as the file has it, and named.
#[test]
fn a_void_that_is_no_hollow_nor_outside_is_named() {
    let cube = cube(0.0, 10.0);
    let voids = [
        (block([8.0, 4.0, 4.0], [12.0, 6.0, 6.0]), HollowDoubt::Meets),
        (
            block([10.0, 4.0, 4.0], [12.0, 6.0, 6.0]),
            HollowDoubt::Meets,
        ),
        (block([8.0, 4.0, 4.0], [10.0, 6.0, 6.0]), HollowDoubt::Meets),
        (block([-1.0; 3], [11.0; 3]), HollowDoubt::Around),
    ];
    for (v, why) in &voids {
        let b = with_voids(&cube, &[(v, true)]);
        let note = Note::VoidNotInside {
            shell: skin(1, v),
            outer: skin(0, &cube),
            why: *why,
        };
        assert_eq!(b.notes, [note]);
        assert_eq!(b.body.faces().len(), 12);
    }
}
/// A void left out keeps the numbers 0.8.0 gave its faces, unused, so that those of the void listed
/// after it name the faces they named: one inside after one or two outside, and between them. By
/// the file's own lists they are the same, and each face of a void left out is said to be.
#[test]
fn a_void_left_out_leaves_its_numbers_unused() {
    let (outer, inside) = (cube(0.0, 10.0), cube(4.0, 6.0));
    let away = [30.0, 40.0].map(|x| block([x, 4.0, 4.0], [x + 2.0, 6.0, 6.0]));
    let lists = [
        (vec![&away[0], &inside], 12),
        (vec![&away[0], &away[1], &inside], 18),
        (vec![&away[0], &inside, &away[1]], 12),
        (vec![&inside, &away[0]], 6),
    ];
    for (voids, first) in lists {
        let list: Vec<_> = voids.iter().map(|v| (*v, true)).collect();
        let text = voids_file((&outer, false), &list);
        let want: Vec<usize> = (0..6).chain(first..first + 6).collect();
        for rule in [Numbering::V0_8, Numbering::File] {
            let opts = ReadOptions::default().numbering_by(rule);
            let b = imported(&text, &opts).built.remove(0);
            close(measured(&b.body).0, 992.0);
            assert_eq!(b.face_numbers(), want, "{rule:?}");
            let left = b.source_faces();
            let left = left.iter().filter(|f| f.became == Became::LeftOut).count();
            let gone = if rule == Numbering::File {
                voids.len() - 1
            } else {
                0
            };
            assert_eq!(left, 6 * gone, "{rule:?}");
        }
    }
}

/// The solid of `text` built on `limit` units with proofs as `proofs` says.
fn on_budget(text: &str, proofs: Proofs, limit: u64, stop: &Stop) -> Result<Built, BuildError> {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let mut read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let body = read.bodies.remove(0);
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit).with_proofs(proofs);
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    scx_step::build(&ex, &body, &mut cx)
}

/// On any budget a solid with voids is refused as out of budget, or each void not placed is counted
/// in one note: a ball outside, a cube inside and a ball inside, 1000 - 8 - 4 pi / 3. A void not
/// placed takes its volume off whether it is inside or not.
#[test]
fn a_short_budget_counts_the_voids_it_did_not_place() {
    let outer = cube(0.0, 10.0);
    let (away, inside) = (ball([30.0, 5.0, 5.0], 1.0), cube(4.0, 6.0));
    let round = ball([2.0, 2.0, 2.0], 1.0);
    let text = voids_file(
        (&outer, false),
        &[(&inside, true), (&away, true), (&round, true)],
    );
    let of_ball = 4.0 / 3.0 * PI;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut seen = BTreeSet::new();
        let mut limit = 200;
        while limit < 400_000 {
            match on_budget(&text, proofs, limit, &Stop::new()) {
                Ok(b) => {
                    let left_out = |n: &Note| matches!(n, Note::OutsideVoidLeftOut { .. });
                    let gone = b.notes.iter().any(left_out);
                    let unplaced: Vec<usize> = (b.notes.iter())
                        .filter_map(|n| match n {
                            Note::VoidsNotPlaced { outer: o, voids } => {
                                assert_eq!(*o, skin(0, &outer));
                                Some(*voids)
                            }
                            _ => None,
                        })
                        .collect();
                    assert!(unplaced.len() <= 1, "{limit}: {:?}", b.notes);
                    assert_eq!(b.notes.len(), usize::from(gone) + unplaced.len());
                    let unplaced = unplaced.first().copied().unwrap_or(0);
                    // The second void is the one outside.
                    assert!(gone || unplaced >= 2, "{limit}: {:?}", b.notes);
                    let balls = if gone { 1.0 } else { 2.0 };
                    close(measured(&b.body).0, 992.0 - balls * of_ball);
                    seen.insert(unplaced);
                }
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e}"),
            }
            limit += limit / 60;
        }
        assert!(seen.contains(&0) && seen.len() > 1, "{proofs:?}: {seen:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = on_budget(&text, proofs, 400_000, &stop);
        assert!(matches!(stopped, Err(BuildError::Cancelled)));
    }
}

/// A void whose place the geometry leaves open is kept and named, not passed over: a ball that
/// exceeds the solid, a ball about the same centre, by less than two faces can be told apart.
#[test]
fn a_void_whose_place_is_open_is_named() {
    let (outer, void) = (ball([0.0; 3], 10.0), ball([0.0; 3], 10.000_005));
    let b = with_voids(&outer, &[(&void, true)]);
    let note = Note::VoidNotInside {
        shell: skin(1, &void),
        outer: skin(0, &outer),
        why: HollowDoubt::Open,
    };
    assert_eq!(b.notes, [note]);
    assert_eq!(b.body.faces().len(), 2);
}

/// What is told of a void hangs neither on the others nor on the order of the list, nor on which
/// way the outer shell is written, nor on proofs: one beside the cube, one in it, one that crosses it.
#[test]
fn each_void_is_told_by_itself() {
    let outer = cube(0.0, 10.0);
    let voids = [
        block([20.0; 3], [22.0; 3]),
        cube(4.0, 6.0),
        block([9.0, 1.0, 1.0], [11.0, 3.0, 3.0]),
    ];
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        for (inward, proofs) in [
            (false, Proofs::Prove),
            (true, Proofs::Prove),
            (false, Proofs::Sample),
        ] {
            let list = order.map(|k| (&voids[k], true));
            let text = voids_file((&outer, inward), &list);
            let b = on_budget(&text, proofs, 50_000_000, &Stop::new()).unwrap();
            let shell = |void: usize| {
                let at = order.iter().position(|&k| k == void).unwrap();
                skin(at as u64 + 1, &voids[void])
            };
            let mut want = vec![Note::OutsideVoidLeftOut { shell: shell(0) }];
            let crosses = Note::VoidNotInside {
                shell: shell(2),
                outer: skin(0, &outer),
                why: HollowDoubt::Meets,
            };
            let first = order.iter().find(|&&k| k != 1) == Some(&0);
            want.insert(usize::from(first), crosses);
            if inward {
                let shell = skin(0, &outer);
                want.push(Note::TurnedShell { shell });
            }
            assert_eq!(b.notes, want, "{order:?} {inward} {proofs:?}");
            close(measured(&b.body).0, 984.0);
        }
    }
}
