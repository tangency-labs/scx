// Written for solidcorex. Apache-2.0.
//! What reading walks, counted in points read: a curve or surface that does not read is walked
//! once, however many entities lie on it, what is kept of it does not grow with them, and one
//! that was nested too deep is still read from where it is not (row PF12146).

use std::fmt::Write as _;
use std::sync::atomic::Ordering;

use super::super::geom::{Associated, Curve};
use super::{MAX_GEOM_DEPTH, Reader};
use crate::error::{Limit, P21Error};
use crate::exchange::Exchange;
use crate::units::Units;

const MM: Units = Units { len: 1.0, ang: 1.0 };
/// Points in a list whose last one is not in the file.
const LONG: usize = 50;

/// A plane `#5`, a circle on it `#6`, and a 2D spline `#7` of [`LONG`] points and one that is
/// missing; then `more`.
fn file(more: &str) -> Exchange {
    let mut list = String::new();
    let mut points = String::new();
    for k in 0..LONG {
        write!(points, "#{}=CARTESIAN_POINT('',({k}.,0.));", 100 + k).unwrap();
        write!(list, "#{},", 100 + k).unwrap();
    }
    let text = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
         #1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));\
         #3=DIRECTION('',(1.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);#5=PLANE('',#4);\
         #6=CIRCLE('',#4,5.);{points}\
         #7=QUASI_UNIFORM_CURVE('',1,({list}#99),.UNSPECIFIED.,.F.,.F.);\
         #8=DEFINITIONAL_REPRESENTATION('',(#7),$);\
         {more}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match crate::parse(&text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{text}", e.one_line()),
    }
}

/// The points read for `n` curves `#1000`, `#1001`, ..., each written by `each` from its own
/// thousands: `#1000 + k` and what it lies on from `#2000 + k` up. Whether they read is `reads`.
fn points_read(n: u64, reads: bool, each: impl Fn(u64) -> String) -> usize {
    let ex = file(&(0..n).map(each).collect::<String>());
    let mut reader = Reader::new(&ex, MM);
    for k in 0..n {
        assert_eq!(reader.curve(1000 + k).is_ok(), reads);
    }
    reader.points_read.into_inner()
}

#[test]
fn what_does_not_read_is_walked_once_for_all_that_lie_on_it() {
    let on = |k: u64, item: &str| {
        format!(
            "#{}=SURFACE_CURVE('',#6,(#98,#{}),.CURVE_3D.);{item}",
            1000 + k,
            2000 + k
        )
    };
    // The control: one representation for all pcurves.
    let common = |k: u64| on(k, &format!("#{}=PCURVE('',#5,#8);", 2000 + k));
    // Each pcurve its own representation, of the same curve.
    let own = |k: u64| {
        let (p, r) = (2000 + k, 3000 + k);
        on(
            k,
            &format!("#{p}=PCURVE('',#5,#{r});#{r}=DEFINITIONAL_REPRESENTATION('',(#7),$);"),
        )
    };
    // Each its own trimmed curve of that curve.
    let nested = |k: u64| {
        let (p, r, t) = (2000 + k, 3000 + k, 4000 + k);
        on(
            k,
            &format!(
                "#{p}=PCURVE('',#5,#{r});#{r}=DEFINITIONAL_REPRESENTATION('',(#{t}),$);\
                 #{t}=TRIMMED_CURVE('',#7,(0.),(1.),.T.,.PARAMETER.);"
            ),
        )
    };
    // Each its own surface swept from the curve, read in space.
    let swept = |k: u64| {
        on(
            k,
            &format!("#{}=SURFACE_OF_REVOLUTION('',#7,#4);", 2000 + k),
        )
    };
    // The curve in space itself is bad: each curve on it is refused.
    let bad = |k: u64| format!("#{}=SURFACE_CURVE('',#7,(#5),.CURVE_3D.);", 1000 + k);
    let cases: [(bool, &dyn Fn(u64) -> String); 5] = [
        (true, &common),
        (true, &own),
        (true, &nested),
        (true, &swept),
        (false, &bad),
    ];
    for (k, (reads, each)) in cases.into_iter().enumerate() {
        // The long list, and at most the points of the circle and of the plane.
        let once = points_read(1, reads, each);
        assert!((LONG..=LONG + 3).contains(&once), "{k}: {once}");
        assert_eq!(points_read(40, reads, each), once, "{k}");
    }
}

/// A curve can fail in the plane and read in space, or fail in one surface's parameters and read
/// in another's: neither answers for the other, whichever comes first.
#[test]
fn a_failure_is_of_the_space_it_was_read_in() {
    // Points of three coordinates are none of the plane.
    let ex = file(
        "#20=QUASI_UNIFORM_CURVE('',1,(#1,#21),.UNSPECIFIED.,.F.,.F.);\
         #21=CARTESIAN_POINT('',(1.,0.,0.));\
         #22=DEFINITIONAL_REPRESENTATION('',(#20),$);#23=PCURVE('',#5,#22);",
    );
    for plane_first in [true, false] {
        let mut reader = Reader::new(&ex, MM);
        if plane_first {
            assert!(reader.pcurve(23).is_err());
        }
        assert!(reader.curve(20).is_ok());
        assert!(reader.pcurve(23).is_err());
    }
    // A circle in a plane's lengths is none in a cylinder's angles and lengths.
    let ex = file(
        "#20=CARTESIAN_POINT('',(0.,0.));#21=AXIS2_PLACEMENT_2D('',#20,$);\
         #22=CIRCLE('',#21,1.);#23=DEFINITIONAL_REPRESENTATION('',(#22),$);\
         #24=PCURVE('',#5,#23);#25=CYLINDRICAL_SURFACE('',#4,5.);#26=PCURVE('',#25,#23);",
    );
    let inches = Units {
        len: 25.4,
        ang: 1.0,
    };
    for order in [[24, 26], [26, 24]] {
        let mut reader = Reader::new(&ex, inches);
        for id in order {
            assert_eq!(reader.pcurve(id).is_ok(), id == 24);
        }
    }
}

/// Trimmed curves of trimmed curves, `#1000` the outermost and each next one on `#1001`, ...,
/// `n` of them, the last on `on`.
fn chain(n: usize, on: u64) -> String {
    let mut out = String::new();
    for k in 0..n {
        let basis = if k + 1 == n { on } else { 1001 + k as u64 };
        write!(
            out,
            "#{}=TRIMMED_CURVE('',#{basis},(0.),(1.),.T.,.PARAMETER.);",
            1000 + k
        )
        .unwrap();
    }
    out
}

#[test]
fn what_was_nested_too_deep_reads_from_less_deep() {
    let ex = file(&chain(MAX_GEOM_DEPTH + 1, 6));
    let mut reader = Reader::new(&ex, MM);
    for _ in 0..2 {
        assert!(reader.curve(1000).is_err());
    }
    assert!(reader.curve(1001).is_ok());
    // What it lies on has been read now.
    assert!(reader.curve(1000).is_ok());

    // The curve on two surfaces reads at the end of the chain, and what is under one of the
    // surfaces is past the limit there.
    let ex = file(&format!(
        "{}#20=SURFACE_CURVE('',#6,(#21,#5),.CURVE_3D.);\
         #21=OFFSET_SURFACE('',#22,1.,.F.);#22=OFFSET_SURFACE('',#5,1.,.F.);",
        chain(MAX_GEOM_DEPTH - 1, 20)
    ));
    let mut reader = Reader::new(&ex, MM);
    assert!(reader.curve(1000).is_ok());
    assert!(reader.unread_associated().contains(&21));
    let curve = reader.curve(20).unwrap();
    let Curve::SurfaceCurve { associated, .. } = &*curve else {
        panic!("{curve:?}")
    };
    assert!(
        associated
            .iter()
            .all(|a| matches!(a, Associated::Surface(_))),
        "{associated:?}"
    );
    assert!(reader.unread_associated().is_empty());
}

/// The frames of an error, and the bytes of the file's text in it.
fn size(mut e: &P21Error) -> (usize, usize) {
    let text = super::name_in(&mut e.clone()).map_or(0, |(_, name)| name.len());
    let mut frames = 1;
    while let P21Error::Within { source, .. } = e {
        frames += 1;
        e = source;
    }
    (frames, text)
}

/// How many failures `reader` keeps, their frames, and the bytes of the file's text in them.
fn kept(reader: &Reader<'_>) -> (usize, usize, usize) {
    assert!(reader.curves.partial.is_empty() && reader.surfaces.partial.is_empty());
    let curves = reader
        .curves
        .whole
        .values()
        .filter_map(|c| c.as_ref().err());
    let surfaces = reader.surfaces.whole.values();
    curves
        .chain(surfaces.filter_map(|s| s.as_ref().err()))
        .map(size)
        .fold((0, 0, 0), |(n, f, t), (frames, text)| {
            (n + 1, f + frames, t + text)
        })
}

/// A long chain on something missing gives each entity the failure a reader of its own gives it,
/// whichever is read first: the way to what is missing, or the entity at the nesting limit. The
/// one failure kept is of what is missing.
#[test]
fn a_chain_keeps_one_failure_and_tells_the_same_in_every_order() {
    const LENGTH: usize = 192;
    let mut surfaces = String::new();
    for k in 0..LENGTH {
        let basis = if k + 1 == LENGTH { 98 } else { 2001 + k };
        write!(
            surfaces,
            "#{}=OFFSET_SURFACE('',#{basis},1.,.F.);",
            2000 + k
        )
        .unwrap();
    }
    let ex = file(&format!("{}{surfaces}", chain(LENGTH, 98)));
    let read = |reader: &mut Reader<'_>, k: usize| {
        let k = k as u64;
        let curve = reader.curve(1000 + k).unwrap_err();
        (curve, reader.surface(2000 + k).unwrap_err())
    };
    let alone: Vec<_> = (0..LENGTH)
        .map(|k| read(&mut Reader::new(&ex, MM), k))
        .collect();
    for (k, (curve, surface)) in alone.iter().enumerate() {
        // The missing one is nested `below` deep under this one.
        let below = LENGTH - k;
        let steps = below.min(MAX_GEOM_DEPTH + 1);
        for (e, first) in [(curve, 1000), (surface, 2000)] {
            assert_eq!(size(e).0, steps + 1, "{k}");
            let limit = MAX_GEOM_DEPTH;
            let at = k + steps;
            let id = if at == LENGTH {
                98
            } else {
                (first + at) as u64
            };
            let deep = P21Error::Exhausted(Limit::TooDeep { id, limit });
            assert_eq!(*e.innermost() == deep, below > MAX_GEOM_DEPTH, "{k}: {e:?}");
        }
    }
    let outermost_first: Vec<usize> = (0..LENGTH).collect();
    let innermost_first: Vec<usize> = (0..LENGTH).rev().collect();
    for order in [outermost_first, innermost_first] {
        let mut reader = Reader::new(&ex, MM);
        for _ in 0..2 {
            for &k in &order {
                assert_eq!(read(&mut reader, k), alone[k], "{k}");
            }
        }
        assert_eq!(kept(&reader), (2, 2, 0));
    }
}

/// A name out of the file is in the error a caller gets, and in none that is kept, also where
/// each entity is itself at fault for what it names.
#[test]
fn no_name_out_of_the_file_is_kept() {
    let name = "A".repeat(4096);
    let mut more = format!("#99={name}('');");
    for k in 0..100 {
        write!(
            more,
            "#{}=TRIMMED_CURVE('',#99,(0.),(1.),.T.,.PARAMETER.);\
             #{}=CIRCLE('',#99,1.);#{}=OFFSET_SURFACE('',#99,1.,.F.);#{}=PLANE('',#99);\
             #{}=SURFACE_CURVE('',#6,(#99,#{}),.CURVE_3D.);",
            1000 + k,
            2000 + k,
            3000 + k,
            4000 + k,
            5000 + k,
            4000 + k
        )
        .unwrap();
    }
    let ex = file(&more);
    let mut reader = Reader::new(&ex, MM);
    for k in 0..100 {
        for e in [
            reader.curve(1000 + k).unwrap_err(),
            reader.curve(2000 + k).unwrap_err(),
            reader.surface(3000 + k).unwrap_err(),
            reader.surface(4000 + k).unwrap_err(),
        ] {
            assert_eq!(size(&e), (2, 4096), "{k}");
        }
        assert!(reader.curve(5000 + k).is_ok());
    }
    // #99 as a curve and as a surface, and each circle and plane.
    assert_eq!(kept(&reader), (202, 402, 0));
}

/// What a chain lost at the nesting limit it has again once what was lost has been read, and the
/// reader's list says what a request made now would lose.
#[test]
fn a_poorer_answer_is_not_given_again() {
    fn at_the_end(reader: &mut Reader<'_>) -> Associated {
        let mut c = reader.curve(1000).unwrap();
        while let Curve::Trimmed { basis, .. } = &*c {
            c = basis.clone();
        }
        let Curve::SurfaceCurve { associated, .. } = &*c else {
            panic!("{c:?}")
        };
        associated[0].clone()
    }
    let ex = file(&format!(
        "{}#20=SURFACE_CURVE('',#6,(#21),.CURVE_3D.);\
         #21=OFFSET_SURFACE('',#22,1.,.F.);#22=OFFSET_SURFACE('',#5,1.,.F.);",
        chain(MAX_GEOM_DEPTH - 1, 20)
    ));
    // Read in between: the curve itself, the surface, or what the surface lies on.
    for between in [20, 21, 22] {
        let mut reader = Reader::new(&ex, MM);
        for _ in 0..2 {
            assert_eq!(at_the_end(&mut reader), Associated::Unread(21));
            assert_eq!(reader.unread_associated(), [21].into());
        }
        if between == 20 {
            assert!(reader.curve(between).is_ok());
        } else {
            assert!(reader.surface(between).is_ok());
        }
        assert!(reader.unread_associated().is_empty(), "{between}");
        assert!(matches!(at_the_end(&mut reader), Associated::Surface(_)));
        assert!(reader.unread_associated().is_empty());
    }
}

/// The reader's list, asked for twice: the same, and the second time nothing is read.
fn listed(reader: &mut Reader<'_>) -> Vec<u64> {
    let first = reader.unread_associated();
    let read = reader.points_read.load(Ordering::Relaxed);
    assert_eq!(reader.unread_associated(), first);
    assert_eq!(reader.points_read.load(Ordering::Relaxed), read);
    first.into_iter().collect()
}

/// A surface that reads once its profile's curve is known comes to an item no request came to
/// before. The first list after that names it, as a new request of the outermost curve does.
#[test]
fn a_loss_first_met_on_the_way_again_is_in_the_same_list() {
    for (missing, trims) in [(true, 10), (true, 9), (false, 10), (false, 9)] {
        let item = if missing { "" } else { "#24=PLANE('',#4);" };
        let ex = file(&format!(
            "{}#20=SURFACE_CURVE('',#6,(#21),.CURVE_3D.);\
             #21=SURFACE_OF_LINEAR_EXTRUSION('',#22,#26);\
             #22=SURFACE_CURVE('',#23,(#24),.CURVE_3D.);#23=CIRCLE('',#4,3.);\
             #26=VECTOR('',#2,1.);{item}",
            chain(trims, 20)
        ));
        // With nine, all of it is within the limit.
        let deep = trims == 10;
        let lost: &[u64] = if missing || deep { &[24] } else { &[] };
        let mut reader = Reader::new(&ex, MM);
        assert!(reader.curve(1000).is_ok());
        assert_eq!(listed(&mut reader), if deep { &[21] } else { lost });
        assert!(reader.curve(23).is_ok());
        assert_eq!(listed(&mut reader), lost, "{missing}, {trims}");
        assert!(reader.curve(1000).is_ok());
        assert_eq!(listed(&mut reader), lost, "{missing}, {trims}");
        // The item itself: one in the file is good from now on.
        assert_eq!(reader.surface(24).is_ok(), !missing);
        let lost: &[u64] = if missing { &[24] } else { &[] };
        assert_eq!(listed(&mut reader), lost, "{missing}, {trims}");
        assert!(reader.curve(1000).is_ok());
        assert_eq!(listed(&mut reader), lost, "{missing}, {trims}");
    }
}

/// Surfaces that are each lost for a curve only the next one's reading comes to: once the last
/// curve is read all are good, in one list, whichever way they are numbered and at a cost that
/// grows as their number does.
#[test]
fn one_that_reads_frees_the_next() {
    let points = |n: u64, up: bool| {
        // The numbers of surface `k` and of what it lies on start at `at(k)`.
        let at = |k: u64| 10_000 + 100 * if up { k } else { n - k };
        let mut more = "#26=VECTOR('',#2,1.);".to_owned();
        for k in 0..=n {
            let a = at(k);
            // The curve all wait for: `a + 5`, one deeper than is read under the trims.
            write!(more, "#{}=CIRCLE('',#4,3.);", a + 5).unwrap();
            if k == 0 {
                continue;
            }
            write!(
                more,
                "#{a}=SURFACE_OF_LINEAR_EXTRUSION('',#{},#26);\
                 #{}=SURFACE_CURVE('',#{},(#{}),.CURVE_3D.);\
                 #{}=TRIMMED_CURVE('',#{},(0.),(1.),.T.,.PARAMETER.);\
                 #{}=TRIMMED_CURVE('',#{},(0.),(1.),.T.,.PARAMETER.);\
                 #{}=SURFACE_OF_LINEAR_EXTRUSION('',#{},#26);\
                 #{}=SURFACE_CURVE('',#6,(#{a}),.CURVE_3D.);",
                a + 1,
                a + 1,
                a + 2,
                a + 4,
                a + 2,
                a + 3,
                a + 3,
                a + 5,
                a + 4,
                at(k - 1) + 5,
                a + 6
            )
            .unwrap();
            let trims = MAX_GEOM_DEPTH as u64 - 4;
            for t in 0..trims {
                let basis = if t + 1 == trims { a + 6 } else { a + 11 + t };
                write!(
                    more,
                    "#{}=TRIMMED_CURVE('',#{basis},(0.),(1.),.T.,.PARAMETER.);",
                    a + 10 + t
                )
                .unwrap();
            }
        }
        let ex = file(&more);
        let mut reader = Reader::new(&ex, MM);
        for k in 1..=n {
            assert!(reader.curve(at(k) + 10).is_ok());
        }
        assert_eq!(listed(&mut reader).len() as u64, n);
        assert!(reader.curve(at(n) + 5).is_ok());
        assert!(listed(&mut reader).is_empty());
        reader.points_read.into_inner()
    };
    for up in [true, false] {
        let [ten, twenty, forty] = [10, 20, 40].map(|n| points(n, up));
        assert_eq!(forty - twenty, 2 * (twenty - ten));
    }
}
