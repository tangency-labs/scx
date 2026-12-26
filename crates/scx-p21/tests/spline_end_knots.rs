// Written for solidcorex.
//! A B-spline whose end knot has the multiplicity degree + 2, with one control point more that
//! nothing uses: it reads as the spline without that point and its weight, and the reader says
//! what it left out. One more still, or as many inside, is refused, and so is a count that does
//! not fit the points the file lists. Every expected spline is the same one written as
//! ISO 10303-42 asks, read by the same reader.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::{Curve, Surface};
use scx_p21::part42::read::Reader;
use scx_p21::units::Units;
use scx_p21::{Exchange, P21Error, parse};

const MM: Units = Units { len: 1.0, ang: 1.0 };

/// Points #1 to #5, and #9 a point far off them all, listed where nothing uses it.
const POINTS: &str = "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(1.,2.,0.));\
#3=CARTESIAN_POINT('',(3.,2.,1.));#4=CARTESIAN_POINT('',(4.,0.,0.));\
#5=CARTESIAN_POINT('',(6.,1.,0.));#9=CARTESIAN_POINT('',(700.,-800.,900.));\n";

fn file(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{POINTS}{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// Curve #20 of degree 3 on `points`, with the knots written as `multiplicities` and `knots`.
fn cubic(points: &str, multiplicities: &str, knots: &str) -> String {
    format!(
        "#20=B_SPLINE_CURVE_WITH_KNOTS('',3,({points}),.UNSPECIFIED.,.F.,.F.,\
         ({multiplicities}),({knots}),.UNSPECIFIED.);"
    )
}

/// Curve #20 of `data`, and what the reader left out.
fn curve(data: &str) -> Result<(Arc<Curve>, BTreeMap<u64, usize>), P21Error> {
    let ex = file(data);
    let mut r = Reader::new(&ex, MM);
    let c = r.curve(20)?;
    Ok((c, r.unused_points().clone()))
}

/// Surface #20 of `data`, and what the reader left out.
fn surface(data: &str) -> Result<(Arc<Surface>, BTreeMap<u64, usize>), P21Error> {
    let ex = file(data);
    let mut r = Reader::new(&ex, MM);
    let s = r.surface(20)?;
    Ok((s, r.unused_points().clone()))
}

fn none() -> BTreeMap<u64, usize> {
    BTreeMap::new()
}

/// `count` control points of #20 left out.
fn left(count: usize) -> BTreeMap<u64, usize> {
    BTreeMap::from([(20, count)])
}

/// The refusal of #20 for `cause`.
fn refused(cause: EntityCause) -> P21Error {
    P21Error::entity(20, cause).within(20)
}

/// The refusal of a multiplicity in the simple form of a curve, whose parameter 6 lists them.
fn too_many_times() -> P21Error {
    refused(EntityCause::BadParam {
        index: 6,
        expected: "knot multiplicities from 1 to the degree + 1",
    })
}

#[test]
fn a_curve_reads_without_the_end_point_nothing_uses() {
    let plain = curve(&cubic("#1,#2,#3,#4", "4,4", "0.,1.")).unwrap();
    assert_eq!(plain.1, none());
    for (points, multiplicities, count) in [
        ("#1,#2,#3,#4,#9", "4,5", 1),
        ("#9,#1,#2,#3,#4", "5,4", 1),
        ("#9,#1,#2,#3,#4,#9", "5,5", 2),
    ] {
        let read = curve(&cubic(points, multiplicities, "0.,1.")).unwrap();
        assert_eq!(read, (plain.0.clone(), left(count)), "{multiplicities}");
    }
}

/// The other end may be a knot of any multiplicity, the knots between keep theirs, and a knot
/// written twice counts as one with both multiplicities.
#[test]
fn the_other_knots_keep_their_multiplicities() {
    let plain = curve(&cubic("#1,#2,#3,#4,#5", "4,1,4", "0.,0.5,1.")).unwrap();
    for (points, multiplicities, knots) in [
        ("#1,#2,#3,#4,#5,#9", "4,1,5", "0.,0.5,1."),
        ("#9,#1,#2,#3,#4,#5", "5,1,4", "0.,0.5,1."),
        ("#1,#2,#3,#4,#5,#9", "4,1,4,1", "0.,0.5,1.,1."),
        ("#9,#1,#2,#3,#4,#5", "2,3,1,4", "0.,0.,0.5,1."),
    ] {
        let read = curve(&cubic(points, multiplicities, knots)).unwrap();
        assert_eq!(read, (plain.0.clone(), left(1)), "{multiplicities}");
    }
    let open = curve(&cubic("#1,#2,#3,#4", "4,1,1,1,1", "0.,1.,2.,3.,4.")).unwrap();
    let read = curve(&cubic("#9,#1,#2,#3,#4", "5,1,1,1,1", "0.,1.,2.,3.,4.")).unwrap();
    assert_eq!(read, (open.0, left(1)));
}

/// The weights are the points' own: the unused point's goes with it, at either end.
#[test]
fn an_unused_point_takes_its_weight_with_it() {
    let rational = |points: &str, multiplicities: &str, weights: &str| {
        curve(&format!(
            "#20=(BOUNDED_CURVE()B_SPLINE_CURVE(3,({points}),.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS(({multiplicities}),(0.,1.),.UNSPECIFIED.)CURVE()\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({weights}))\
             REPRESENTATION_ITEM(''));"
        ))
    };
    let plain = rational("#1,#2,#3,#4", "4,4", "1.,2.,3.,4.").unwrap().0;
    let last = rational("#1,#2,#3,#4,#9", "4,5", "1.,2.,3.,4.,50.");
    assert_eq!(last, Ok((plain.clone(), left(1))));
    let first = rational("#9,#1,#2,#3,#4", "5,4", "50.,1.,2.,3.,4.");
    assert_eq!(first, Ok((plain, left(1))));
    // A weight short is refused: the file lists one per point, the unused one's too.
    assert_eq!(
        rational("#1,#2,#3,#4,#9", "4,5", "1.,2.,3.,4."),
        Err(refused(EntityCause::Invalid(InvalidValue::WeightCount)))
    );
}

/// Degree + 3 at an end, or degree + 2 inside, is no spline, with as many points as such knots
/// ask for or not.
#[test]
fn any_higher_multiplicity_is_refused() {
    for (points, multiplicities, knots) in [
        ("#1,#2,#3,#4,#9,#9", "4,6", "0.,1."),
        ("#9,#9,#1,#2,#3,#4", "6,4", "0.,1."),
        ("#1,#2,#3,#4", "4,6", "0.,1."),
        ("#1,#2,#3,#4,#5,#4,#3,#2,#1", "4,5,4", "0.,0.5,1."),
        // One past the end knot's own on the same knot, written apart.
        ("#1,#2,#3,#4,#9,#9", "4,5,1", "0.,1.,1."),
    ] {
        assert_eq!(
            curve(&cubic(points, multiplicities, knots)),
            Err(too_many_times()),
            "{multiplicities}"
        );
    }
    // The same knots written in parts none of which is too many.
    for (points, multiplicities, knots) in [
        ("#1,#2,#3,#4,#9,#9", "4,3,3", "0.,1.,1."),
        ("#1,#2,#3,#4,#5,#4,#3,#2,#1", "4,2,3,4", "0.,0.5,0.5,1."),
    ] {
        assert_eq!(
            curve(&cubic(points, multiplicities, knots)),
            Err(refused(EntityCause::Invalid(InvalidValue::KnotVector))),
            "{multiplicities}"
        );
    }
}

/// An end knot written once too often is read only with the point to match, as knots that are
/// right otherwise: any other such list is refused for its multiplicity, as it always was.
#[test]
fn an_end_knot_once_too_often_needs_its_point() {
    for (points, multiplicities, knots) in [
        ("#1,#2,#3,#4", "4,5", "0.,1."),
        ("#1,#2,#3,#4,#9,#9", "4,5", "0.,1."),
        ("#1,#2,#3,#4", "5,5", "0.,1."),
        ("#1,#2,#3,#4,#9", "4,5", "1.,0."),
        ("#1,#2,#3,#4,#9", "4,5", "0.,1.,2."),
        ("#1", "5", "0."),
    ] {
        assert_eq!(
            curve(&cubic(points, multiplicities, knots)),
            Err(too_many_times()),
            "{points} on {multiplicities}"
        );
    }
    // Written in two parts neither of which is too many.
    assert_eq!(
        curve(&cubic("#1,#2,#3,#4", "4,3,2", "0.,1.,1.")),
        Err(refused(EntityCause::Invalid(InvalidValue::KnotVector)))
    );
}

/// Knots that fit the points listed, but leave no more of them than the degree once the unused
/// one is out, are no spline: refused for their multiplicity, as they always were. One more is
/// the shortest spline there is.
#[test]
fn as_few_points_as_the_degree_beside_the_unused_one_are_refused() {
    for (points, multiplicities, knots) in [
        ("#9,#1,#2,#3", "5,3", "0.,1."),
        ("#1,#2,#3,#9", "3,5", "0.,1."),
        ("#9,#1,#2,#3", "5,1,2", "0.,0.5,1."),
    ] {
        assert_eq!(
            curve(&cubic(points, multiplicities, knots)),
            Err(too_many_times()),
            "{multiplicities}"
        );
    }
    // Written in two parts neither of which is too many.
    assert_eq!(
        curve(&cubic("#9,#1,#2,#3", "3,2,3", "0.,0.,1.")),
        Err(refused(EntityCause::Invalid(InvalidValue::KnotVector)))
    );
    for (points, multiplicities, count) in [
        ("#9,#1,#2,#3,#4", "5,4", 1),
        ("#9,#1,#2,#3,#4,#9", "5,5", 2),
    ] {
        let read = curve(&cubic(points, multiplicities, "0.,1.")).unwrap();
        let (plain, _) = curve(&cubic("#1,#2,#3,#4", "4,4", "0.,1.")).unwrap();
        assert_eq!(read, (plain, left(count)), "{multiplicities}");
    }
}

/// The same in either direction of a surface, and for a curve in its parameters.
#[test]
fn a_surface_or_pcurve_left_too_few_points_is_refused() {
    let too_many = |index: usize| {
        refused(EntityCause::BadParam {
            index,
            expected: "knot multiplicities from 1 to the degree + 1",
        })
    };
    for (u, v, index) in [
        ("3,1", "2,2", 8),
        ("1,3", "2,2", 8),
        ("2,2", "3,1", 9),
        ("2,2", "1,3", 9),
    ] {
        let read = surface(&format!(
            "#20=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.,\
             ({u}),({v}),(0.,1.),(0.,1.),.UNSPECIFIED.);"
        ));
        assert_eq!(read, Err(too_many(index)), "{u} {v}");
    }
    let ex = file(
        "#10=DIRECTION('',(0.,0.,1.));#11=DIRECTION('',(1.,0.,0.));\
         #12=AXIS2_PLACEMENT_3D('',#1,#10,#11);#13=PLANE('',#12);\
         #14=CARTESIAN_POINT('',(0.,0.));#15=CARTESIAN_POINT('',(5.,1.));\
         #20=B_SPLINE_CURVE_WITH_KNOTS('',1,(#14,#15),.UNSPECIFIED.,.F.,.F.,\
         (3,1),(0.,1.),.UNSPECIFIED.);\
         #21=DEFINITIONAL_REPRESENTATION('',(#20),#22);\
         #22=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
         REPRESENTATION_CONTEXT('',''));#23=PCURVE('',#13,#21);",
    );
    let e = Reader::new(&ex, MM).pcurve(23).unwrap_err();
    assert_eq!(e.innermost(), &too_many(6));
}

/// A net loses the unused row, the unused column or both, with their weights.
#[test]
fn a_surface_reads_without_the_rows_and_columns_nothing_uses() {
    let net = |rows: &str, u: &str, v: &str, weights: &str| {
        surface(&format!(
            "#20=(BOUNDED_SURFACE()B_SPLINE_SURFACE(1,1,({rows}),.UNSPECIFIED.,.F.,.F.,.F.)\
             B_SPLINE_SURFACE_WITH_KNOTS(({u}),({v}),(0.,1.),(0.,1.),.UNSPECIFIED.)\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({weights}))\
             REPRESENTATION_ITEM('')SURFACE());"
        ))
    };
    let (plain, all) = net("(#1,#2),(#3,#4)", "2,2", "2,2", "(1.,2.),(3.,4.)").unwrap();
    assert_eq!(all, none());
    for (rows, u, v, weights, count) in [
        (
            "(#1,#2),(#3,#4),(#9,#9)",
            "2,3",
            "2,2",
            "(1.,2.),(3.,4.),(7.,8.)",
            2,
        ),
        (
            "(#9,#1,#2),(#9,#3,#4)",
            "2,2",
            "3,2",
            "(9.,1.,2.),(9.,3.,4.)",
            2,
        ),
        (
            "(#9,#9,#9),(#1,#2,#9),(#3,#4,#9)",
            "3,2",
            "2,3",
            "(7.,7.,7.),(1.,2.,7.),(3.,4.,7.)",
            5,
        ),
    ] {
        let read = net(rows, u, v, weights).unwrap();
        assert_eq!(read, (plain.clone(), left(count)), "{u} {v}");
    }
    // Degree + 3 in v: the complex record's own parameter 1 lists v's multiplicities.
    assert_eq!(
        net(
            "(#1,#2,#9,#9),(#3,#4,#9,#9)",
            "2,2",
            "2,4",
            "(1.,2.,1.,1.),(3.,4.,1.,1.)"
        ),
        Err(refused(EntityCause::BadParam {
            index: 1,
            expected: "knot multiplicities from 1 to the degree + 1",
        }))
    );
}

/// A curve in a surface's parameters reads alike, and is named by its own id.
#[test]
fn a_pcurve_reads_without_the_end_point_nothing_uses() {
    let read = |points: &str, multiplicities: &str| {
        let ex = file(&format!(
            "#10=DIRECTION('',(0.,0.,1.));#11=DIRECTION('',(1.,0.,0.));\
             #12=AXIS2_PLACEMENT_3D('',#1,#10,#11);#13=PLANE('',#12);\
             #14=CARTESIAN_POINT('',(0.,0.));#15=CARTESIAN_POINT('',(5.,1.));\
             #16=CARTESIAN_POINT('',(700.,800.));\
             #20=B_SPLINE_CURVE_WITH_KNOTS('',1,({points}),.UNSPECIFIED.,.F.,.F.,\
             ({multiplicities}),(0.,1.),.UNSPECIFIED.);\
             #21=DEFINITIONAL_REPRESENTATION('',(#20),#22);\
             #22=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
             REPRESENTATION_CONTEXT('',''));#23=PCURVE('',#13,#21);"
        ));
        let mut r = Reader::new(&ex, MM);
        let c = r.pcurve(23).unwrap().curve;
        (c, r.unused_points().clone())
    };
    let (plain, all) = read("#14,#15", "2,2");
    assert_eq!(all, none());
    assert_eq!(read("#14,#15,#16", "2,3"), (plain, left(1)));
}
