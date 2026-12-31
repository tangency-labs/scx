// Written for solidcorex. Apache-2.0.
//! What reading walks, counted in points read: a curve or surface that does not read is walked
//! once, however many entities lie on it, what is kept of it does not grow with them, and one
//! that is nested too deep is still read from where it is not, and what reads does not depend on
//! what was read before (row PF12146).

use std::fmt::Write as _;

use super::super::geom::{Associated, Curve, Surface};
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
fn what_is_nested_too_deep_reads_from_less_deep_alone() {
    let ex = file(&chain(MAX_GEOM_DEPTH + 1, 6));
    let mut reader = Reader::new(&ex, MM);
    for _ in 0..2 {
        assert!(reader.curve(1000).is_err());
    }
    assert!(reader.curve(1001).is_ok());
    // What it lies on has been read now, and it is nested as deep as before.
    assert!(reader.curve(1000).is_err());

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
    // It is lost at the end of the chain still.
    assert_eq!(reader.unread_associated(), [21].into());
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
    let curves = reader
        .curves
        .whole
        .values()
        .filter_map(|(c, _)| c.as_ref().err());
    let surfaces = reader.surfaces.whole.values();
    curves
        .chain(surfaces.filter_map(|(s, _)| s.as_ref().err()))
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

/// What a chain loses at the nesting limit it loses also once what was lost has been read from less
/// deep: the same answer in every order.
#[test]
fn what_was_read_before_does_not_change_an_answer() {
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
    // The surfaces are nested three deep under the last trim: with three trims less than the limit
    // all of it is within.
    for (trims, lost) in [(MAX_GEOM_DEPTH - 2, true), (MAX_GEOM_DEPTH - 3, false)] {
        let ex = file(&format!(
            "{}#20=SURFACE_CURVE('',#6,(#21),.CURVE_3D.);\
             #21=OFFSET_SURFACE('',#22,1.,.F.);#22=OFFSET_SURFACE('',#5,1.,.F.);",
            chain(trims, 20)
        ));
        // Read before: nothing, the curve itself, the surface, or what the surface lies on.
        for before in [None, Some(20), Some(21), Some(22)] {
            let mut reader = Reader::new(&ex, MM);
            match before {
                Some(20) => assert!(reader.curve(20).is_ok()),
                Some(id) => assert!(reader.surface(id).is_ok()),
                None => {}
            }
            for _ in 0..2 {
                let end = at_the_end(&mut reader);
                assert_eq!(end == Associated::Unread(21), lost, "{before:?}");
                assert_eq!(reader.unread_associated().contains(&21), lost);
            }
        }
    }
}

/// How many steps `curve` is nested, along its bases and the first surface each lies on.
fn nested(curve: &Curve) -> usize {
    match curve {
        Curve::Trimmed { basis, .. } => 1 + nested(basis),
        Curve::SurfaceCurve { associated, .. } => match associated.first() {
            Some(Associated::Surface(s)) => match &**s {
                Surface::Extrusion { profile, .. } => 2 + nested(profile),
                _ => 1,
            },
            _ => 1,
        },
        _ => 0,
    }
}

/// Curves each made from the one before, read in that order on a thread with little stack: trims,
/// and curves on a surface swept from the one before. None comes out nested deeper than the limit,
/// and each is what a reader of its own gives.
#[test]
fn a_long_chain_read_from_its_inner_end_stays_within_the_limit() {
    /// The entities of a link by its number and the curve it is made from.
    type Link<'a> = &'a dyn Fn(u64, u64) -> String;
    const LENGTH: u64 = 5_000;
    let trims =
        |k: u64, on: u64| format!("#{k}=TRIMMED_CURVE('',#{on},(0.),(1.),.T.,.PARAMETER.);");
    let swept = |k: u64, on: u64| {
        format!(
            "#{k}=SURFACE_CURVE('',#6,(#{s}),.CURVE_3D.);\
             #{s}=SURFACE_OF_LINEAR_EXTRUSION('',#{on},#26);",
            s = k + LENGTH
        )
    };
    let cases: [(bool, Link<'_>); 2] = [(false, &trims), (true, &swept)];
    for (all_read, link) in cases {
        let mut more = "#26=VECTOR('',#2,1.);".to_owned();
        for k in 0..LENGTH {
            more += &link(1000 + k, if k == 0 { 6 } else { 999 + k });
        }
        let ex = file(&more);
        let read = move || {
            let mut reader = Reader::new(&ex, MM);
            for k in 0..LENGTH {
                let curve = reader.curve(1000 + k);
                assert_eq!(curve.is_ok(), all_read || k < MAX_GEOM_DEPTH as u64, "{k}");
                if let Ok(curve) = &curve {
                    assert!(nested(curve) <= MAX_GEOM_DEPTH + 1, "{k}");
                }
                if k < 40 || k + 1 == LENGTH {
                    assert_eq!(curve, Reader::new(&ex, MM).curve(1000 + k), "{k}");
                }
            }
        };
        let small = std::thread::Builder::new().stack_size(256 << 10);
        small.spawn(read).unwrap().join().unwrap();
    }
}

/// Curves on many surfaces, each swept from the curve before: every one is nested past the limit,
/// and reading them all costs what their number does.
#[test]
fn curves_nested_past_the_limit_are_read_once_for_each_depth() {
    let points = |n: u64| {
        let mut more = "#26=VECTOR('',#2,1.);".to_owned();
        for k in 0..n {
            let (c, on) = (1000 + 10 * k, if k == 0 { 6 } else { 990 + 10 * k });
            write!(more, "#{c}=SURFACE_CURVE('',#{},(", c + 1).unwrap();
            for s in 2..8 {
                write!(more, "{}#{}", if s == 2 { "" } else { "," }, c + s).unwrap();
            }
            write!(more, "),.CURVE_3D.);#{}=CIRCLE('',#4,3.);", c + 1).unwrap();
            for s in 2..8 {
                write!(
                    more,
                    "#{}=SURFACE_OF_LINEAR_EXTRUSION('',#{on},#26);",
                    c + s
                )
                .unwrap();
            }
        }
        let ex = file(&more);
        let mut reader = Reader::new(&ex, MM);
        for k in (0..n).rev() {
            assert!(reader.curve(1000 + 10 * k).is_ok());
        }
        reader.points_read.into_inner()
    };
    let [twenty, forty, eighty] = [20, 40, 80].map(points);
    assert_eq!(eighty - forty, 2 * (forty - twenty));
}
