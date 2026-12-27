// Written for solidcorex. Apache-2.0.
//! PF1696: a cone piece whose hyperbola edge is written as a PARABOLA(1.) lies far off its
//! cone (and its vertices far off the curve). The edge's gap to its face is certified past what
//! a body this size carries, so the import refuses it at once, as `GapPastBody`, instead of
//! spending seconds in a pcurve fit that cannot succeed and then refusing `PcurveFit`.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_4;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_step::{BuildError, Import, ReadOptions, import};

const HEAD: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
const TAIL: &str = "ENDSEC;\nEND-ISO-10303-21;\n";
const CONTEXT: &str = "#90=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#81),#91);\n#91=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#92))GLOBAL_UNIT_ASSIGNED_CONTEXT((#93,#94))REPRESENTATION_CONTEXT('',''));\n#92=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#93,'','');\n#93=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n#94=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n";
const H: f64 = 10.0;
fn cone_piece(
    curve: &str,
    v1: [f64; 3],
    v2: [f64; 3],
    circle_from_v1: bool,
    loops: [&str; 3],
) -> String {
    let mut t = String::from(HEAD);
    t += "#1=CARTESIAN_POINT('',(0.,0.,10.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";
    t += &format!("#5=CONICAL_SURFACE('',#4,10.,{FRAC_PI_4:.15});\n#6=PLANE('',#4);\n");
    t += &format!(
        "#10=CARTESIAN_POINT('',({:.15},{:.15},{:.15}));\n#11=VERTEX_POINT('',#10);\n",
        v1[0], v1[1], v1[2]
    );
    t += &format!(
        "#12=CARTESIAN_POINT('',({:.15},{:.15},{:.15}));\n#13=VERTEX_POINT('',#12);\n",
        v2[0], v2[1], v2[2]
    );
    t += curve;
    t += "#31=EDGE_CURVE('',#11,#13,#30,.T.);\n#42=PLANE('',#41);\n";
    t += "#50=CIRCLE('',#4,10.);\n";
    t += if circle_from_v1 {
        "#51=EDGE_CURVE('',#11,#13,#50,.T.);\n"
    } else {
        "#51=EDGE_CURVE('',#13,#11,#50,.T.);\n"
    };
    t += "#52=VECTOR('',#3,1.);\n#53=LINE('',#10,#52);\n#54=EDGE_CURVE('',#11,#13,#53,.T.);\n";
    for (k, (lp, surface)) in loops.iter().zip(["#5", "#42", "#6"]).enumerate() {
        let b = 60 + 6 * k;
        let mut oes = Vec::new();
        for (j, e) in lp.split(' ').enumerate() {
            let (id, fwd) = e.split_at(e.len() - 1);
            t += &format!(
                "#{}=ORIENTED_EDGE('',*,*,{id},{});\n",
                b + j,
                if fwd == "+" { ".T." } else { ".F." }
            );
            oes.push(format!("#{}", b + j));
        }
        t += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            b + 3,
            oes.join(","),
            b + 4,
            b + 3
        );
        t += &format!("#{}=ADVANCED_FACE('',(#{}),{surface},.T.);\n", b + 5, b + 4);
    }
    t += "#80=CLOSED_SHELL('',(#65,#71,#77));\n#81=MANIFOLD_SOLID_BREP('Piece',#80);\n";
    t += CONTEXT;
    t += TAIL;
    t
}
fn hyperbola_piece() -> String {
    const D: f64 = 4.0;
    let w = (H * H - D * D).sqrt();
    let curve = "#20=CARTESIAN_POINT('',(0.,4.,0.));\n#21=DIRECTION('',(0.,1.,0.));\n#22=AXIS2_PLACEMENT_3D('',#20,#21,#2);\n#30=HYPERBOLA('',#22,4.,4.);\n#40=DIRECTION('',(0.,-1.,0.));\n#41=AXIS2_PLACEMENT_3D('',#20,#40,#3);\n";
    cone_piece(
        curve,
        [-w, D, H],
        [w, D, H],
        false,
        ["#31- #51-", "#31+ #54-", "#51+ #54+"],
    )
}

fn imported(text: &str) -> Import {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    import(&ex, &ReadOptions::default(), &mut cx).unwrap()
}

#[test]
fn the_hyperbola_piece_builds() {
    let r = imported(&hyperbola_piece());
    assert!(r.unbuilt.is_empty(), "{:?}", r.unbuilt);
    assert_eq!(r.built.len(), 1);
}

#[test]
fn a_parabola_far_off_its_cone_is_refused_at_once_by_its_gap() {
    let text = hyperbola_piece().replace("HYPERBOLA('',#22,4.,4.)", "PARABOLA('',#22,1.)");
    let r = imported(&text);
    assert!(r.built.is_empty());
    assert_eq!(r.unbuilt.len(), 1);
    match &r.unbuilt[0].why {
        BuildError::GapPastBody {
            entity, gap, size, ..
        } => {
            assert_eq!(*entity, 31);
            assert!(gap > &2.0, "{gap}");
            assert!(gap * scx_num::consts::MAX_ACCURACY_RATIO > *size, "{size}");
        }
        e => panic!("{e:?}"),
    }
    // (46 s of pcurve fit before the early refusal; CI's job time shows a regression.)
}

#[test]
fn a_zero_focal_distance_is_still_refused_as_malformed() {
    let text = hyperbola_piece().replace("HYPERBOLA('',#22,4.,4.)", "PARABOLA('',#22,0.)");
    let r = imported(&text);
    assert!(
        matches!(r.unbuilt[0].why, BuildError::Malformed(_)),
        "{:?}",
        r.unbuilt
    );
}
