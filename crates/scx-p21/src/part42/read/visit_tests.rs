// Written for solidcorex. Apache-2.0.
//! What reading walks, counted in points read: a curve or surface that does not read is walked
//! once, however many entities lie on it, what is kept of it does not grow with them, and one
//! that is nested too deep is still read from where it is not, and what reads does not depend on
//! what was read before (row PF12146).

use std::fmt::Write as _;
use std::sync::atomic::Ordering;

use scx_num::budget::{Budget, Stop};

use super::super::geom::{Associated, Curve, Surface};
use super::{Ended, ITEMS_A_UNIT, MAX_GEOM_DEPTH, Reader, Work};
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

/// Curves on two surfaces each, both swept from the curve before: all but the first few are nested
/// past the limit, by two to the power of the levels many ways, and reading them all costs what
/// their number does.
#[test]
fn curves_nested_past_the_limit_are_read_once_for_each_depth() {
    let points = |n: u64| {
        let mut more = "#26=VECTOR('',#2,1.);".to_owned();
        for k in 0..n {
            let (c, on) = (1000 + 10 * k, if k == 0 { 6 } else { 990 + 10 * k });
            write!(
                more,
                "#{c}=SURFACE_CURVE('',#{},(#{},#{}),.CURVE_3D.);#{}=CIRCLE('',#4,3.);",
                c + 1,
                c + 2,
                c + 3,
                c + 1
            )
            .unwrap();
            for s in 2..4 {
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
            let curve = reader.curve(1000 + 10 * k).unwrap();
            // Two levels a curve. A curve at the limit has no room for its circle, so the surfaces
            // swept from it are lost.
            let whole = 2 * (usize::try_from(k).unwrap() + 1);
            let read = if whole > MAX_GEOM_DEPTH {
                MAX_GEOM_DEPTH - 1
            } else {
                whole
            };
            assert_eq!(nested(&curve), read, "{k}");
        }
        reader.points_read.into_inner()
    };
    let [twenty, forty, eighty] = [20, 40, 80].map(points);
    assert_eq!(eighty - forty, 2 * (forty - twenty));
}

/// A trim with a fault of its own, far out on a chain: it says the fault where the chain under it is
/// within the limit and the depth where it is not, whether or not it was read before from less deep.
#[test]
fn a_fault_of_its_own_is_told_alike_in_every_order() {
    // Trim #20 lies on six more and has a sense that is none.
    let mut inner = String::new();
    for k in 30..36 {
        let on = if k == 35 { 6 } else { k + 1 };
        write!(
            inner,
            "#{k}=TRIMMED_CURVE('',#{on},(0.),(1.),.T.,.PARAMETER.);"
        )
        .unwrap();
    }
    let bad = "#20=TRIMMED_CURVE('',#30,(0.),(1.),7,.PARAMETER.);";
    // The circle is seven levels under #20.
    for over in 1..=MAX_GEOM_DEPTH {
        let ex = file(&format!("{}{bad}{inner}", chain(over, 20)));
        let alone = Reader::new(&ex, MM).curve(1000).unwrap_err();
        let deep = matches!(
            alone.innermost(),
            P21Error::Exhausted(Limit::TooDeep { .. })
        );
        assert_eq!(deep, over + 7 > MAX_GEOM_DEPTH, "{over}");
        // From the inner end, and from the outer one: the same each time.
        for up in [true, false] {
            let mut reader = Reader::new(&ex, MM);
            let mut trims: Vec<u64> = (0..over as u64).map(|k| 1000 + k).collect();
            trims.push(20);
            if up {
                trims.reverse();
            }
            for id in trims {
                assert_eq!(
                    reader.curve(id),
                    Reader::new(&ex, MM).curve(id),
                    "{over}, {up}, #{id}"
                );
            }
            assert_eq!(reader.curve(1000).unwrap_err(), alone, "{over}, {up}");
        }
    }
}

/// A curve in space `#2000` of `n` control points, a surface `#2001` of `n` by 2, a surface curve
/// `#2002` of the two and a trim `#2003` of that.
fn long(n: usize) -> Exchange {
    let row = |from: usize| {
        let ids: Vec<String> = (0..n).map(|k| format!("#{}", from + k)).collect();
        ids.join(",")
    };
    let mut points = String::new();
    for k in 0..n {
        for (from, y) in [(10_000, 0), (20_000, 1)] {
            write!(points, "#{}=CARTESIAN_POINT('',({k}.,{y}.,0.));", from + k).unwrap();
        }
    }
    file(&format!(
        "{points}#2000=QUASI_UNIFORM_CURVE('',1,({a}),.UNSPECIFIED.,.F.,.F.);\
         #2001=QUASI_UNIFORM_SURFACE('',1,1,(({a}),({b})),.UNSPECIFIED.,.F.,.F.,.F.);\
         #2002=SURFACE_CURVE('',#2000,(#2001),.CURVE_3D.);\
         #2003=TRIMMED_CURVE('',#2002,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);",
        a = row(10_000),
        b = row(20_000),
    ))
}

/// A read that is paid for charges by the length of a list before a point of it is read, also of
/// the surface beside a curve. One that ends for want of budget keeps nothing it did not finish
/// and names nothing as unread: asked again, the curve is the one a read that is not paid for
/// gives. What was read costs nothing more.
#[test]
fn a_paid_read_charges_before_it_reads() {
    let mut last = 0;
    for n in [640, 2_560] {
        let ex = long(n);
        let want = Reader::new(&ex, MM).curve(2003).unwrap();
        let go = Stop::new();
        let mut all = Budget::unlimited();
        let mut reader = Reader::new(&ex, MM);
        let got = reader.curve_paid(2003, &mut all, &go).unwrap().unwrap();
        assert_eq!(got, want);
        let took = all.used();
        let items = 3 * n + 2;
        assert_eq!(took, 4 + items.div_ceil(ITEMS_A_UNIT) as u64);
        assert!(reader.curve_paid(2003, &mut all, &go).unwrap().is_ok());
        assert_eq!(all.used(), took);
        assert!(took > 3 * last, "{last} {took}");
        last = took;
        // One unit for each of the four, `n` items of the curve, two rows and `n` items of each.
        let curve = 3 + n.div_ceil(ITEMS_A_UNIT) as u64;
        for (limit, points) in [
            (0, 0),
            (3, 0),
            (curve - 1, 0),
            (curve, n),
            (took - 1, 2 * n),
        ] {
            let mut reader = Reader::new(&ex, MM);
            let ended = reader.curve_paid(2003, &mut Budget::new(limit), &go);
            assert!(matches!(ended, Err(Ended::Exhausted(_))), "{n} {limit}");
            assert_eq!(
                reader.points_read.load(Ordering::Relaxed),
                points,
                "{n} {limit}"
            );
            assert!(reader.unread_associated().is_empty(), "{n} {limit}");
            let again = reader.curve_paid(2003, &mut Budget::new(took), &go);
            assert_eq!(again.unwrap().unwrap(), want, "{n} {limit}");
        }
        assert!(
            Reader::new(&ex, MM)
                .curve_paid(2003, &mut Budget::new(took), &go)
                .is_ok()
        );
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        let mut reader = Reader::new(&ex, MM);
        let ended = reader.curve_paid(2003, &mut budget, &stop);
        assert!(matches!(ended, Err(Ended::Stopped(_))));
        assert_eq!(budget.used(), 0);
        assert_eq!(reader.points_read.load(Ordering::Relaxed), 0);
    }
}

/// A list with a fault at its end costs its whole length, once: the fault is known after that.
#[test]
fn a_paid_read_of_a_wrong_list_costs_its_length() {
    let ex = file("");
    let mut reader = Reader::new(&ex, MM);
    let go = Stop::new();
    let mut budget = Budget::unlimited();
    assert!(reader.curve_paid(7, &mut budget, &go).unwrap().is_err());
    assert_eq!(budget.used(), 2);
    assert!(reader.curve_paid(7, &mut budget, &go).unwrap().is_err());
    assert_eq!(budget.used(), 2);
}

/// A set stop ends the request for a curve that is known, right or wrong, as it does the first one,
/// and what is known stays so.
#[test]
fn a_set_stop_ends_a_request_for_what_is_known_too() {
    let ex = file("");
    let (go, stop) = (Stop::new(), Stop::new());
    stop.set();
    for (id, reads) in [(6, true), (7, false)] {
        let mut reader = Reader::new(&ex, MM);
        let mut budget = Budget::unlimited();
        let cold = reader.curve_paid(id, &mut budget, &stop);
        assert!(matches!(cold, Err(Ended::Stopped(_))), "{id}");
        assert_eq!(budget.used(), 0, "{id}");
        let first = reader.curve_paid(id, &mut budget, &go).unwrap();
        assert_eq!(first.is_ok(), reads, "{id}");
        let took = budget.used();
        let warm = reader.curve_paid(id, &mut budget, &stop);
        assert!(matches!(warm, Err(Ended::Stopped(_))), "{id}");
        let again = reader.curve_paid(id, &mut Budget::new(0), &go).unwrap();
        assert_eq!(again, first, "{id}");
        assert_eq!(budget.used(), took, "{id}");
    }
}

/// Where the budget ends at one item of a surface curve's list, the items after it were not
/// reached: none is named as unread, be it one that would read or one that is no reference. With
/// enough, the second is.
#[test]
fn a_spent_read_names_no_item_it_did_not_reach() {
    for (items, unread) in [("#5,$", vec![10]), ("#5,#5", vec![])] {
        let ex = file(&format!("#10=SURFACE_CURVE('',#6,({items}),.CURVE_3D.);"));
        let want = Reader::new(&ex, MM).curve(10).unwrap();
        let go = Stop::new();
        for limit in [1, 2] {
            let mut reader = Reader::new(&ex, MM);
            let ended = reader.curve_paid(10, &mut Budget::new(limit), &go);
            assert!(matches!(ended, Err(Ended::Exhausted(_))), "{items} {limit}");
            assert!(reader.unread_associated().is_empty(), "{items} {limit}");
            let again = reader.curve_paid(10, &mut Budget::new(3), &go);
            assert_eq!(again.unwrap().unwrap(), want, "{items} {limit}");
            let named: Vec<u64> = reader.unread_associated().into_iter().collect();
            assert_eq!(named, unread, "{items} {limit}");
        }
    }
}

/// A stop set while a list is walked ends the walk within [`ITEMS_A_UNIT`] items, and every step
/// after it.
#[test]
fn a_stop_ends_a_long_walk() {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = Work {
        by: Some((&mut budget, &stop)),
        ..Work::free()
    };
    let walked = (0..1_000)
        .take_while(|&k| {
            if k == 500 {
                stop.set();
            }
            work.poll(1, k).is_ok()
        })
        .count();
    assert!((500..500 + ITEMS_A_UNIT).contains(&walked), "{walked}");
    assert!(work.pay(1, 0).is_err() && work.charge(1, 0).is_err());
    assert!(matches!(work.ended, Some(Ended::Stopped(_))));
}
