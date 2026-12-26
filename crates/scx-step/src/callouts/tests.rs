// Written for solidcorex. Apache-2.0.
//! What the reads of callouts take from their budgets, counted: a list is paid for before it is
//! walked, and one that is not paid for takes nothing.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::fmt::Write as _;

use scx_p21::part42::read::Reader as P42;
use scx_p21::{Exchange, Param};

use super::reader::{name_of, numbers, text};
use super::strokes::path;
use super::{Budget, Skip, Stroke};
use crate::pmi::Reader;

fn file(entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// An aspect costs 1, each relationship looked at 1 and each entry of a usage 1. With one less
/// nothing comes of it, the list that did not fit is not paid for, and a shorter one still reads.
#[test]
fn an_aspect_pays_for_its_lists_before_they_are_walked() {
    let mut s = String::new();
    // A composite of 50 relationships to one child of 20 faces, a datum feature that leaves 20
    // faces to its datum, and an aspect of one face.
    s += "#1=COMPOSITE_SHAPE_ASPECT('',$,$,.T.);\n#2=SHAPE_ASPECT('',$,$,.T.);\n\
          #3=DATUM_FEATURE('',$,$,.T.);\n#4=DATUM('',$,$,.F.,'A');\n#5=SHAPE_ASPECT('',$,$,.T.);\n\
          #6=SHAPE_ASPECT_RELATIONSHIP('','',#3,#4);\n\
          #7=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#5,$,#100);\n";
    for k in 0..50 {
        writeln!(s, "#{}=SHAPE_ASPECT_RELATIONSHIP('','',#1,#2);", 10 + k).unwrap();
    }
    for k in 0..20 {
        let face = 100 + k;
        writeln!(
            s,
            "#{face}=ADVANCED_FACE('',(),$,.T.);\n\
             #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#2,$,#{face});\n\
             #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#4,$,#{face});",
            200 + k,
            300 + k
        )
        .unwrap();
    }
    let ex = file(&s);
    let r = Reader::new(&ex);
    for (aspect, lists) in [(1, [50, 20]), (3, [1, 20])] {
        let cost = 1 + lists[0] + lists[1];
        let mut left = cost;
        assert_eq!(
            r.items_within(aspect, &mut left).unwrap().unwrap().len(),
            20
        );
        assert_eq!(left, 0);
        // The second list does not fit.
        let mut left = cost - 1;
        assert!(r.items_within(aspect, &mut left).is_none());
        assert_eq!(left, 19);
        // The first does not.
        let mut left = lists[0];
        assert!(r.items_within(aspect, &mut left).is_none());
        assert_eq!(left, lists[0] - 1);
        // Named again and again, no more is ever walked than was there to pay for.
        let mut left = 3 * cost + 10;
        let read = (0..100).filter(|_| r.items_within(aspect, &mut left).is_some());
        assert_eq!(read.count(), 3);
        assert!(left <= 10);
    }
    let mut left = 2;
    assert_eq!(r.items_within(5, &mut left).unwrap().unwrap().len(), 1);
}

/// A part of a line takes two points, as many as it gives; an arc one.
#[test]
fn a_part_of_a_line_takes_two_points() {
    let ex = file(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(1.,0.,0.));\n#3=VECTOR('',#2,1.);\n\
         #4=LINE('',#1,#3);\n#5=AXIS2_PLACEMENT_3D('',#1,$,$);\n#6=CIRCLE('',#5,2.);\n\
         #7=TRIMMED_CURVE('',#4,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(3.)),.T.,.PARAMETER.);\n\
         #8=TRIMMED_CURVE('',#6,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.);\n",
    );
    let units = scx_p21::units::Units::default();
    let mut p42 = P42::new(&ex, units);
    let mut left = 5;
    let mut points = 0;
    while let Ok(p) = path(&ex, &mut p42, 7, &mut left) {
        let [Stroke::Line(l)] = &p[..] else {
            panic!("{p:?}")
        };
        points += l.len();
    }
    assert_eq!((points, left), (4, 1));
    path(&ex, &mut p42, 8, &mut left).unwrap();
    assert_eq!(left, 0);
}

/// A name is numbered once for each occurrence that has it, and relationships compare numbers.
/// A font comes from its style as the file's own text, and is copied when it is paid for.
#[test]
fn shared_text_is_not_copied_before_it_is_paid_for() {
    let long = "n".repeat(1600);
    let ex = file(&format!(
        "#1=ANNOTATION_CURVE_OCCURRENCE('{long}',(),$);\n#2=ANNOTATION_CURVE_OCCURRENCE('{long}',(),$);\n\
         #3=ANNOTATION_CURVE_OCCURRENCE('{long}x',(),$);\n#4=ANNOTATION_CURVE_OCCURRENCE('',(),$);\n\
         #5=PRESENTATION_STYLE_ASSIGNMENT((#6));\n#6=CURVE_STYLE('',#7,$,$);\n\
         #7=DRAUGHTING_PRE_DEFINED_CURVE_FONT('{long}');\n#8=STYLED_ITEM('',(#5),$);\n"
    ));
    let named = numbers(&ex, 1..=4);
    assert_eq!(named.len(), 3);
    assert!(named[&1] == named[&2] && named[&1] != named[&3]);
    let own = ex.get(7).unwrap().params()[0].as_str().unwrap();
    let styles: Option<&Param> = ex.get(8).unwrap().params().get(1);
    let font = crate::presentation::line(&ex, &mut crate::presentation::Long::default(), styles)
        .font
        .unwrap();
    assert!(core::ptr::eq(font, own));
    let name = name_of(ex.get(1).unwrap());
    let mut left = Budget {
        points: 0,
        triangles: 0,
        entries: 150,
    };
    assert_eq!(text(name, &mut left).unwrap(), long);
    assert_eq!(text(font, &mut left), Err(Skip::TooMuch));
    assert_eq!(left.entries, 50);
}
