// Written for solidcorex. Apache-2.0.
//! What a limit leaves out of the read is not among what the read takes.

#![allow(clippy::unwrap_used)]

use std::collections::BTreeSet;

use scx_p21::exchange::Exchange;
use scx_p21::parse;

use super::super::parts::border;
use super::super::{Fault, UnreadKind};
use super::{Graph, Links, Reading};
use crate::ReadOptions;

/// A table of one ply at 30 degrees. The part is made from the table (#23) and the ply from a
/// tape (#24). The table has the basis (#40) of the ply's angle (#50), and #52 relates the two.
const ONE: &str = "\
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2))REPRESENTATION_CONTEXT('',''));
#10=PRODUCT_DEFINITION_FORMATION('','',$);
#11=PRODUCT_DEFINITION_FORMATION('','',$);
#12=PRODUCT_DEFINITION_FORMATION('','',$);
#13=PRODUCT_DEFINITION('part','',#10,$);
#14=PRODUCT_DEFINITION('ply','',#11,$);
#15=PRODUCT_DEFINITION('tape','',#12,$);
#16=PLY_LAMINATE_TABLE('','',#10,$);
#17=PLY_LAMINATE_SEQUENCE_DEFINITION('','',#10,$);
#21=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#16,#17,$);
#22=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#17,#14,$);
#23=MAKE_FROM_USAGE_OPTION('3','','',#13,#16,1,'',$);
#24=MAKE_FROM_USAGE_OPTION('4','','',#14,#15,1,'',$);
#30=CARTESIAN_POINT('',(0.,0.,0.));
#31=DIRECTION('',(0.,0.,1.));
#32=DIRECTION('',(1.,0.,0.));
#33=(AXIS2_PLACEMENT_3D(#31,#32)CARTESIAN_11()GEOMETRIC_REPRESENTATION_ITEM()PLACEMENT(#30)REPRESENTATION_ITEM(''));
#40=REINFORCEMENT_ORIENTATION_BASIS('',(#33),#4);
#41=PROPERTY_DEFINITION('basis','',#16);
#42=PROPERTY_DEFINITION_REPRESENTATION(#41,#40);
#49=MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(0.5),#2);
#50=PLY_ANGLE_REPRESENTATION('',(#49),#4);
#51=PROPERTY_DEFINITION('orientation','',#14);
#53=PROPERTY_DEFINITION_REPRESENTATION(#51,#50);
#52=PLY_ORIENTATION_ANGLE('','',#40,#50);
";

fn one() -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AP242'));\nENDSEC;\nDATA;\n\
         {ONE}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    parse(&text).unwrap().exchange
}

/// Walks [`ONE`] with `links` and `steps` left; gives the walk to `seen`, and what it took.
fn walked(links: usize, steps: usize, seen: impl Fn(&Reading<'_>)) -> BTreeSet<u64> {
    let (ex, normal, opts) = (one(), Exchange::default(), ReadOptions::default());
    let graph = Graph::new(&ex);
    let border = border(&ex, &graph, None);
    let mut r = Reading::new(&ex, &graph, &normal, border, &opts, true);
    (r.links, r.steps) = (Links(links), Links(steps));
    r.walk();
    seen(&r);
    r.taken().0
}

/// The ply's steps are its angle's one item, once for a thickness and once for the angle, and
/// then the basis. With two of them the angle is read, and the basis by the table, but nothing
/// joins the two: the ply is said, and the relationship is not taken.
#[test]
fn an_angle_whose_basis_a_limit_leaves_out_does_not_take_the_relationship() {
    let whole = walked(9, 3, |r| {
        assert_eq!(r.unread.unread, []);
        let ply = r.out.plies.first().unwrap();
        assert_eq!(ply.orientations.first().unwrap().rosette, Some(0));
    });
    let records = [14, 16, 17, 23, 24, 33, 40, 49, 50, 52];
    assert_eq!(whole, BTreeSet::from(records));

    let short = walked(9, 2, |r| {
        let unread = r.unread.unread.iter();
        let unread: Vec<_> = unread.map(|u| (u.entity, u.what.name())).collect();
        assert_eq!(unread, [(14, UnreadKind::TooMany.name())]);
        let ply = r.out.plies.first().unwrap();
        assert_eq!(ply.orientations.first().unwrap().rosette, None);
        assert_eq!(r.out.tables.first().unwrap().rosettes, [0]);
    });
    let records = records.into_iter().filter(|id| *id != 52);
    assert_eq!(short, records.collect());
}

/// Of a table whose chain a limit ends only the table is taken: neither what the part is made
/// from nor the ply's material was looked at.
#[test]
fn a_table_that_is_a_fault_does_not_take_what_joins_it() {
    let taken = walked(1, 9, |r| {
        let why: Vec<_> = r.out.faults.iter().map(|f| &f.why).collect();
        assert_eq!(why, [&Fault::TooMany]);
    });
    assert_eq!(taken, BTreeSet::from([16]));
}
