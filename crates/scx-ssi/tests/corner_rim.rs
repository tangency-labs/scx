// Written for solidcorex. Apache-2.0.
//! Row `PF2438`: a vertex blend's corner patch whose rim lies on a boss's wall, where the
//! blend's other rim, on the boss's fillet, meets it and the fillet is tangent to the wall (a
//! fillet case's third step, its Full check). Along the wall's rim the field's slope across
//! the rim falls to nothing at the corner. The rim contact's rows decide each rim square: the
//! first row (the slope across the rim) is of the sign of the rest, so it only lifts the
//! field, and only the first rows' coefficients against that sign widen the band of the
//! exact zeros. Both pairs were refused `Unresolved` before.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::general::{self, Traced};
use scx_surface::{Cylinder, Surface, Torus};

/// The corner patch, row by row (`u` index major): each line a control point `x y z`.
const POINTS: &str = "
13.330794910708763 -14.912057083643727 11.910839511702708
13.331476350282646 -14.912934551171869 11.88597844999245
13.331774216153583 -14.91342958841902 11.86111078048938
13.331950079332943 -14.91383393441108 11.83625543014368
13.332091432771156 -14.914244843518171 11.81141856448371
13.332220484436082 -14.914686629420004 11.786601562187977
13.320484279005004 -14.920736341622202 11.919828417930644
13.321102207206689 -14.921520789182884 11.894940196344875
13.321372897548327 -14.921958775595375 11.870048409566461
13.321533182809073 -14.922314798000526 11.845168601602557
13.321662281039108 -14.922677024463027 11.82030581875023
13.32178030015049 -14.923067492417566 11.795461169641072
13.310197952596186 -14.929441651214253 11.928802116053363
13.31075072941062 -14.930133523541082 11.903889602219904
13.310993068578057 -14.930515421285595 11.878976067335609
13.311136751646915 -14.930824178451985 11.85407398216287
13.311252616929098 -14.931138737213931 11.829187378283523
13.31135864538291 -14.931478824616573 11.80431712181234
13.299935714561085 -14.93817283975462 11.937760232339508
13.300421427327876 -14.938772286962879 11.912826317247344
13.300633978874352 -14.93909877733105 11.887893422088485
13.300759783965583 -14.939361056712178 11.862971256982638
13.300861195393846 -14.939628700460554 11.838062944293258
13.300954039927584 -14.939919090651891 11.81316913541071
13.289697349039182 -14.946929728558743 11.946702396077612
13.290113669458155 -14.947436444479962 11.921749992217721
13.290294597922005 -14.947707771225993 11.89680014323855
13.290400863996455 -14.947923937683786 11.87186011275698
13.29048622807968 -14.948145010051439 11.846932219940356
13.290564335086174 -14.948385990344065 11.822016929395462
13.279482641354013 -14.955712132914192 11.955628239594393
13.279826682504211 -14.956125193443985 11.93066027908985
13.279973615215397 -14.956341006141582 11.905695901322426
13.280058162265872 -14.956510850276342 11.88074023771452
13.280125383542217 -14.956685139079383 11.855794910328605
13.280186713922634 -14.956876458826343 11.830860224962986
13.269291378137007 -14.964519862072146 11.964537398271782
13.269559694710988 -14.96483772546642 11.939556832912741
13.26966972189167 -14.96499707967346 11.914580369915408
13.26972985102589 -14.965119817972973 11.88961132304874
13.269776332165605 -14.965246555381448 11.864650723451991
13.269818361460331 -14.965387426176159 11.839698746129715
13.25912334745168 -14.973352719238864 11.973429510562589
13.259312508805841 -14.973573874158175 11.948439319493742
13.259382736769242 -14.973675858732797 11.923453233292944
13.259415765371756 -14.97375074088125 11.898473068658056
13.259438925090894 -14.973829191169504 11.873499374013543
13.259459144549202 -14.973918855384314 11.848532222108638
13.24897833891828 -14.982210501567126 11.982304218004908
13.249087220553221 -14.982336058349125 11.957307438392897
13.249116984132518 -14.982382304152619 11.932314209417925
13.249122386153282 -14.98241104170023 11.907325200379475
13.249121730406904 -14.982442851569026 11.882340594905534
13.249119650680184 -14.982482855696752 11.857360394472934
13.238856143838888 -14.991093000147591 11.991161165235187
13.238892801416004 -14.991134464088137 11.966160984236222
13.238890300973294 -14.991136669686876 11.941163111246068
13.238876127436065 -14.99113072155341 11.916167515959613
13.238859462493279 -14.991126970425347 11.891174167846648
13.238842624054014 -14.991127984260679 11.866183036291385
13.228756555322962 -15 12.00000000000002
13.228756555322963 -15 11.97500000000002
13.228756555322963 -15 11.95000000000002
13.228756555322963 -15 11.925000000000022
13.228756555322963 -15 11.900000000000022
13.228756555322963 -15 11.875000000000021";

/// The corner patch's weights, in the points' order.
const WEIGHTS: &str = "
0.999679253537988 0.9996168332231283 0.9995554816209868 0.999495196791801 0.9994359767958083 0.9993778196932461
0.9997413225613712 0.9996856511341147 0.9996309249522219 0.9995771424495106 0.9995243020597977 0.9994724022169008
0.9997971807948286 0.9997481488139546 0.9996999421049158 0.9996525594383194 0.9996059995847728 0.999560261314883
0.9998466606207841 0.9998041574666969 0.9997623631761252 0.999721276818532 0.9996808974633802 0.9996412241801329
0.9998895927846576 0.9998535066486162 0.9998180166051778 0.9997831219835684 0.9997488221130141 0.9997151163227405
0.9999258063935107 0.9998960242667008 0.9998667291720096 0.9998379206581587 0.9998095982738693 0.9997817615678627
0.9999551289146729 0.9999315365771241 0.9999083259954851 0.9998854968965153 0.9998630490069744 0.999840982053622
0.9999773861743512 0.9999598681836976 0.9999426305316992 0.9999256730804909 0.999908995692208 0.9998925982289861
0.9999924023562213 0.9999808420363057 0.9999694645722608 0.9999582699177145 0.9999472580262945 0.9999364288516283
1 0.9999942794293201 0.9999886482425571 0.9999831064397109 0.9999776540207815 0.9999722909857691
1 1 1 1 1 1";

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|x| x.parse().unwrap()).collect()
}

/// The blend's corner: degree (10, 5), one span, its `u = 1` rim on the wall and its
/// `v = 0` rim on the fillet, meeting at the corner `(sqrt 175, -15, 12)`.
fn corner() -> (Surface, Extent2d) {
    let knots = |d: usize, a: f64, b: f64| {
        let mut k = vec![a; d + 1];
        k.extend(vec![b; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let points: Vec<[f64; 3]> = numbers(POINTS).as_chunks::<3>().0.to_vec();
    let net = Net::new(11, 6, points).unwrap();
    let weights = Net::new(11, 6, numbers(WEIGHTS)).unwrap();
    let s = NurbsSurface::new(
        knots(10, 0.96875, 1.0),
        knots(5, 0.0, 0.03125),
        net,
        Some(weights),
    )
    .unwrap();
    // The face's own trim, just inside the rims.
    let e = Extent2d::from_bounds(
        0.96875,
        6.702_329_794_947_653e-7,
        0.999_999_999_528_941_6,
        0.03125,
    )
    .unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

fn origin() -> Point3 {
    Point3::new(3.996_802_888_650_563_5e-15, -1.021_405_182_655_144e-14, 0.0)
}

/// The boss's wall: radius 20 about `z`.
fn wall() -> (Surface, Extent2d) {
    let f = Frame::from_axes(
        origin(),
        Vec3::new(0.817_868_193_157_977_1, 0.575_405_612_260_174_3, 0.0),
        Vec3::new(0.0, -0.0, 1.000_000_000_000_000_2),
    )
    .unwrap();
    let c = Cylinder::new(f, Length::from_mm(19.999_999_999_999_996), Sense::Forward).unwrap();
    let e = Extent2d::from_bounds(
        -6.394_884_621_840_903e-14,
        5.000_000_355_271_405_6e-6,
        125.663_706_143_591_63,
        20.000_000_000_000_01,
    )
    .unwrap();
    (Surface::Cylinder(c), e)
}

/// The boss's fillet: major radius 22, minor 2, about `z` at height 12, reversed.
fn fillet() -> (Surface, Extent2d) {
    let o = origin();
    let f = Frame::from_axes(
        Point3::new(o.x, o.y, 12.000_000_000_000_005),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -0.0, 1.0),
    )
    .unwrap();
    let t = Torus::new(
        f,
        Length::from_mm(21.999_999_999_999_996),
        Length::from_mm(2.0),
        Sense::Reversed,
    )
    .unwrap();
    let e = Extent2d::from_bounds(
        0.865_318_696_429_633_1,
        0.217_666_977_954_765_2,
        1.098_937_685_998_680_4,
        0.554_090_130_935_588_5,
    )
    .unwrap();
    (Surface::Torus(t), e)
}

fn traced(side: (Surface, Extent2d)) -> Traced {
    let (a, ea) = side;
    let (b, eb) = corner();
    let acc = [Accuracy::new(Length::from_mm(5e-6)).unwrap(); 2];
    general::intersect(
        &a,
        &ea,
        &b,
        &eb,
        acc,
        Resolution::default(),
        Length::from_mm(6.25e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Points along each branch, with its ends.
fn along(t: &Traced) -> Vec<Point3> {
    t.branches
        .iter()
        .flat_map(|b| {
            let d = b.curve.domain();
            (0..=16).map(move |i| {
                let at = d.min() + (d.max() - d.min()) * f64::from(i) / 16.0;
                let side = if i == 16 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let [x, y, z] = b.curve.point(at, side).unwrap();
                Point3::new(x, y, z)
            })
        })
        .collect()
}

const TOL: f64 = 1e-5;

/// The fillet's distance from `q`: positive outside its tube.
fn off_fillet(q: Point3) -> f64 {
    hypot(hypot(q.x, q.y) - 22.0, q.z - 12.0) - 2.0
}

#[test]
fn wall_answers_the_corner_by_its_rim() {
    let t = traced(wall());
    // Two stretches of the rim, from the corner (z = 12) and before its end (z = 11.875):
    // between them the rim's field is signed past the exact threshold (no exact common point,
    // the rim off the wall by its rounding), as before this row.
    assert_eq!(
        (t.branches.len(), t.touches.len(), t.nodes.len()),
        (2, 0, 0)
    );
    // On the wall, along the blend's rim there: the line `x = sqrt 175`, `y = -15`.
    for q in along(&t) {
        assert!((hypot(q.x, q.y) - 20.0).abs() <= TOL, "{q:?} off the wall");
        assert!(
            hypot(q.x - 175.0_f64.sqrt(), q.y + 15.0) <= TOL,
            "{q:?} off the rim"
        );
        assert!(
            (11.875 - TOL..=12.0 + TOL).contains(&q.z),
            "{q:?} past the corner patch"
        );
    }
}

#[test]
fn fillet_answers_the_corner_by_its_rim() {
    let t = traced(fillet());
    assert_eq!(
        (t.branches.len(), t.touches.len(), t.nodes.len()),
        (1, 0, 0)
    );
    // On the fillet within the tolerance, along the face's edge on it (the trim 6.7e-7 inside
    // the patch's rim `v = 0`): truth by the fillet's closed form.
    let (b, e) = corner();
    for q in along(&t) {
        assert!(off_fillet(q).abs() <= TOL, "{q:?} off the fillet");
        let near = (0..=4096).any(|i| {
            let u = e.x_min() + (e.x_max() - e.x_min()) * f64::from(i) / 4096.0;
            (b.point(Point2::new(u, e.y_min())) - q).length() <= 1e-4
        });
        assert!(near, "{q:?} off the face's rim");
    }
}
