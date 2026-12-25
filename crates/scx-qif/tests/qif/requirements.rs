// Written for solidcorex. Apache-2.0.
//! A part's PMI as features, datums and characteristics, on the plate of [`bodies::plate`]: its
//! faces are found by where they are, and every expected number comes from its measures.

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI};

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_qif::{
    Body, Header, LengthUnit, Mark, Omission, Part, QifError, RequirementCause, Requirements,
    Written, write,
};
use scx_step::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Limits, Location, Material, Measured, On, Pmi,
    Qualifier, Record, Size, Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind,
    Zone,
};
use scx_surface::Surface;

use crate::bodies::{self, V, frame, run};
use crate::model::{certified, document, kept, uuid};
use crate::tree::{Node, same_in_inches};

/// The faces of the plate 40 x 30 x 10: hole of radius 4 at (20, 15), corner rounded by 5.
struct Plate {
    body: Brep,
    bottom: On,
    top: On,
    left: On,
    front: On,
    hole: On,
    round: On,
}

const fn face(f: FaceId) -> On {
    On {
        body: 0,
        item: Item::Face(f),
    }
}

const fn edge(e: EdgeId) -> On {
    On {
        body: 0,
        item: Item::Edge(e),
    }
}

impl Plate {
    fn new() -> Self {
        let body = bodies::plate();
        let plane = |axis: usize, at: f64| {
            body.faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(_))
                        && f.uses().all(|u| {
                            let p = u.start().point();
                            ([p.x, p.y, p.z][axis] - at).abs() < 1e-9
                        })
                })
                .unwrap()
                .id()
        };
        let cylinder = |r: f64| {
            body.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == r))
                .unwrap()
                .id()
        };
        Self {
            bottom: face(plane(2, 0.0)),
            top: face(plane(2, 10.0)),
            left: face(plane(0, 0.0)),
            front: face(plane(1, 0.0)),
            hole: face(cylinder(4.0)),
            round: face(cylinder(5.0)),
            body,
        }
    }

    fn write(&self, r: Requirements) -> Result<Written, QifError> {
        self.write_in(LengthUnit::Millimetre, r)
    }

    fn write_in(&self, unit: LengthUnit, r: Requirements) -> Result<Written, QifError> {
        let part = Part::new("Plate", vec![Body::new("Plate", &self.body)]).requiring(r);
        run(|cx| write(&document(), &Header::default().in_unit(unit), &part, cx))
    }

    /// The document of `pmi`, all of it written. The one in inches says the same.
    fn all(&self, name: &str, pmi: Pmi<On>) -> Node {
        let w = self.write(of(pmi.clone())).unwrap();
        assert_eq!(w.omitted, []);
        let mm = Node::read(&kept(name, certified(w)));
        let w = self.write_in(LengthUnit::Inch, of(pmi)).unwrap();
        let inch = Node::read(&kept(&format!("inch_{name}"), certified(w)));
        let mut seen = BTreeSet::new();
        same_in_inches(&mm, &inch, &mut seen);
        assert!(seen.contains("XYZ"));
        mm
    }

    /// Why `pmi` is refused.
    fn refused(&self, pmi: Pmi<On>) -> QifError {
        self.write(of(pmi)).unwrap_err()
    }
}

fn of(pmi: Pmi<On>) -> Requirements {
    Requirements {
        pmi,
        marks: Vec::new(),
    }
}

fn datum(letters: &str, items: Vec<On>) -> Datum<On> {
    Datum {
        letters: letters.to_owned(),
        items,
    }
}

fn plain(letters: &str) -> Compartment {
    DatumRef {
        letters: letters.to_owned(),
        material: None,
    }
    .into()
}

fn dimension(measured: Measured<On>, value: f64) -> Dimension<On> {
    Dimension {
        measured,
        value,
        limits: None,
        qualifier: None,
        datum: None,
    }
}

fn size(size: Size, items: Vec<On>, value: f64) -> Dimension<On> {
    dimension(Measured::Size { size, items }, value)
}

fn tolerance(kind: ToleranceKind, items: Vec<On>, value_mm: f64) -> Tolerance<On> {
    Tolerance {
        kind,
        name: String::new(),
        value_mm,
        zone: Zone::Width,
        material: None,
        datums: Vec::new(),
        items,
        lower: Vec::new(),
    }
}

/// The element with the number `id`.
fn by_id(root: &Node, id: u32) -> &Node {
    root.all()
        .into_iter()
        .find(|n| n.given("id") == Some(&id.to_string()))
        .unwrap()
}

/// The definition and nominal of the `k`-th characteristic.
fn characteristic(root: &Node, k: usize) -> (&Node, &Node) {
    let c = root.at("Characteristics");
    let n = &c.at("CharacteristicNominals").children[k];
    let d = by_id(
        root,
        n.at("CharacteristicDefinitionId").text.parse().unwrap(),
    );
    let kind = n.name.strip_suffix("CharacteristicNominal").unwrap();
    assert_eq!(d.name, format!("{kind}CharacteristicDefinition"));
    (d, n)
}

/// The definition and nominal of a feature.
fn feature(root: &Node, id: u32) -> (&Node, &Node) {
    let n = by_id(root, id);
    let d = by_id(root, n.at("FeatureDefinitionId").text.parse().unwrap());
    let kind = n.name.strip_suffix("FeatureNominal").unwrap();
    assert_eq!(d.name, format!("{kind}FeatureDefinition"));
    (d, n)
}

fn near(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-9)
}

/// The hole's diameter with its deviations: on the hole's cylinder, which is internal, through
/// (20, 15) along z and as long as the plate is thick, all the way round.
#[test]
fn a_toleranced_diameter_is_on_the_holes_cylinder() {
    let p = Plate::new();
    let mut d = size(Size::Diameter, vec![p.hole], 8.0);
    d.limits = Some(Limits::Deviations {
        upper: 0.05,
        lower: -0.02,
    });
    let root = p.all(
        "diameter",
        Pmi {
            dimensions: vec![d],
            ..Pmi::default()
        },
    );
    let (d, n) = characteristic(&root, 0);
    assert_eq!(d.name, "DiameterCharacteristicDefinition");
    assert_eq!(d.at("Tolerance/MaxValue").text, "0.05");
    assert_eq!(d.at("Tolerance/MinValue").text, "-0.02");
    assert_eq!(d.at("Tolerance/DefinedAsLimit").text, "false");
    assert_eq!(n.at("TargetValue").text, "8");
    let on = n.at("FeatureNominalIds").ids();
    assert_eq!(on.len(), 1);
    let (d, n) = feature(&root, on[0]);
    assert_eq!(n.name, "CylinderFeatureNominal");
    assert_eq!(d.at("InternalExternal").text, "INTERNAL");
    assert_eq!(d.at("Diameter").number(), 8.0);
    assert!(near(&d.at("Length").numbers(), &[10.0]));
    let at = n.at("Axis/AxisPoint").point();
    assert!(near(&at[..2], &[20.0, 15.0]), "{at:?}");
    assert!(n.at("Axis/Direction").point()[2].abs() == 1.0);
    assert!(n.find("Sweep").is_none());
    // The feature names the face it is on.
    let face = by_id(&root, n.at("EntityInternalIds").ids()[0]);
    assert_eq!(face.name, "Face");
    let s = by_id(&root, face.at("Surface").ids()[0]);
    assert_eq!(s.name, "Cylinder23");
    // The part lists what is required of it.
    let part = root.at("Product/PartSet/Part");
    assert_eq!(part.at("FeatureNominalIds").ids(), on);
    assert_eq!(part.at("CharacteristicNominalIds").ids().len(), 1);
}

/// The rounded corner is external and a quarter turn: a segment with its sweep, whose start and
/// end are on the plate's sides.
#[test]
fn a_radius_of_a_rounded_edge_is_on_a_segment_with_its_sweep() {
    let p = Plate::new();
    let root = p.all(
        "radius",
        Pmi {
            dimensions: vec![size(Size::Radius, vec![p.round], 5.0)],
            ..Pmi::default()
        },
    );
    let (d, n) = characteristic(&root, 0);
    assert_eq!(d.name, "RadiusCharacteristicDefinition");
    // No tolerance of its own.
    assert_eq!(d.at("NonTolerance").text, "MEASURED");
    let (d, n) = feature(&root, n.at("FeatureNominalIds").ids()[0]);
    assert_eq!(n.name, "CylindricalSegmentFeatureNominal");
    assert_eq!(d.at("InternalExternal").text, "EXTERNAL");
    assert_eq!(d.at("Diameter").number(), 10.0);
    let turn = n.at("Sweep/DomainAngle").numbers();
    assert!(near(&[turn[1] - turn[0]], &[FRAC_PI_2]), "{turn:?}");
    let (x, z) = (n.at("Sweep/DirBeg").point(), n.at("Axis/Direction").point());
    let y = [
        z[1] * x[2] - z[2] * x[1],
        z[2] * x[0] - z[0] * x[2],
        z[0] * x[1] - z[1] * x[0],
    ];
    // The axis stands at (5, 5): the ends touch x = 0 and y = 0.
    let mut ends: Vec<V> = turn
        .iter()
        .map(|t| [0, 1, 2].map(|i| 5.0 * (fmath::cos(*t) * x[i] + fmath::sin(*t) * y[i])))
        .collect();
    ends.sort_by(|a, b| a[0].total_cmp(&b[0]));
    assert!(near(&ends[0], &[-5.0, 0.0, 0.0]), "{ends:?}");
    assert!(near(&ends[1], &[0.0, -5.0, 0.0]), "{ends:?}");
}

/// A hole whose wall a groove cuts in two is one feature over its whole depth; two holes are two.
#[test]
fn a_grooved_hole_is_one_feature_and_a_pattern_has_one_each() {
    let up = |x: f64| frame([x, 10.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut body = bodies::block([0.0; 3], [60.0, 20.0, 10.0]);
    for x in [15.0, 45.0] {
        body = bodies::cut(&body, &bodies::cylinder(&up(x), 3.0, 12.0));
    }
    let groove = frame([15.0, 10.0, 6.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    body = bodies::cut(&body, &bodies::cylinder(&groove, 5.0, 2.0));
    let holes = |x: f64| -> Vec<On> {
        body.faces()
            .filter(|f| match f.surface() {
                Surface::Cylinder(c) => {
                    (c.frame().origin().x - x).abs() < 1e-9 && c.radius().mm() == 3.0
                }
                _ => false,
            })
            .map(|f| face(f.id()))
            .collect()
    };
    let (split, whole) = (holes(15.0), holes(45.0));
    assert_eq!((split.len(), whole.len()), (2, 1));
    let pmi = Pmi {
        dimensions: vec![dimension(
            Measured::Pattern {
                size: Size::Diameter,
                features: vec![split.clone(), whole],
            },
            6.0,
        )],
        ..Pmi::default()
    };
    let part = Part::new("Pattern", vec![Body::new("Pattern", &body)]).requiring(of(pmi));
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    let root = Node::read(&kept("pattern", certified(w)));
    let (_, n) = characteristic(&root, 0);
    let on = n.at("FeatureNominalIds").ids();
    assert_eq!(on.len(), 2);
    let (d, whole) = feature(&root, on[1]);
    assert_eq!(whole.name, "CylinderFeatureNominal");
    assert!(near(&d.at("Length").numbers(), &[10.0]));
    let (d, split) = feature(&root, on[0]);
    assert_eq!(split.name, "CylinderFeatureNominal");
    assert_eq!(split.at("EntityInternalIds").ids().len(), 2);
    assert!(split.find("Sweep").is_none());
    assert!(near(&d.at("Length").numbers(), &[10.0]));
    let (o, z) = (
        split.at("Axis/AxisPoint").point(),
        split.at("Axis/Direction").point(),
    );
    let mut ends = [o[2], o[2] + 10.0 * z[2]];
    ends.sort_by(f64::total_cmp);
    assert!(near(&ends, &[0.0, 10.0]), "{ends:?}");
}

/// A tolerance of zero at a material condition is one, in a composite frame too. A negative one is
/// none, nor is one that is no number.
#[test]
fn a_zero_tolerance_at_a_material_condition_is_written() {
    let p = Plate::new();
    let zero = |value: f64, lower: f64| {
        let mut t = tolerance(ToleranceKind::Position, vec![p.hole], value);
        t.zone = Zone::Diameter;
        t.material = Some(Material::Maximum);
        t.datums = vec![plain("A")];
        let mut below = t.clone();
        below.value_mm = lower;
        t.lower = vec![below];
        Pmi {
            datums: vec![datum("A", vec![p.bottom])],
            tolerances: vec![t],
            ..Pmi::default()
        }
    };
    let root = p.all("zero", zero(0.0, 0.0));
    let (d, _) = characteristic(&root, 0);
    assert_eq!(d.at("ToleranceValue").text, "0");
    assert_eq!(d.at("MaterialCondition").text, "MAXIMUM");
    let second = d.at("SecondCompositeSegmentPositionDefinition");
    assert_eq!(second.at("ToleranceValue").text, "0");
    for (value, lower) in [
        (-0.1, 0.0),
        (0.0, -0.1),
        (f64::NAN, 0.0),
        (f64::INFINITY, 0.0),
    ] {
        assert_eq!(p.refused(zero(value, lower)).name(), "qif_value");
    }
}

/// Half a hole in a side, parted by a groove, is two bands over the same half turn: no whole
/// cylinder, but two pieces with their sweeps.
#[test]
fn two_bands_of_half_a_hole_are_not_a_whole_one() {
    let at = |z: f64| frame([20.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut body = bodies::block([0.0; 3], [40.0, 20.0, 10.0]);
    body = bodies::cut(&body, &bodies::cylinder(&at(-1.0), 3.0, 12.0));
    body = bodies::cut(&body, &bodies::cylinder(&at(4.0), 5.0, 2.0));
    let bands: Vec<On> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 3.0))
        .map(|f| face(f.id()))
        .collect();
    assert_eq!(bands.len(), 2);
    let pmi = Pmi {
        dimensions: vec![size(Size::Diameter, bands, 6.0)],
        ..Pmi::default()
    };
    let part = Part::new("Half", vec![Body::new("Half", &body)]).requiring(of(pmi));
    let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
    let root = Node::read(&kept("half", certified(w)));
    let (_, n) = characteristic(&root, 0);
    let (_, group) = feature(&root, n.at("FeatureNominalIds").ids()[0]);
    assert_eq!(group.name, "GroupFeatureNominal");
    let pieces = group.at("FeatureNominalIds").ids();
    assert_eq!(pieces.len(), 2);
    for id in pieces {
        let (d, piece) = feature(&root, id);
        assert!(near(&d.at("Length").numbers(), &[4.0]));
        let turn = piece.at("Sweep/DomainAngle").numbers();
        assert!((turn[1] - turn[0] - PI).abs() < 1e-9, "{turn:?}");
        assert_eq!(piece.at("EntityInternalIds").ids().len(), 1);
    }
}

/// A distance between two planes is along their normal; between a hole's axis and a plane too;
/// an angle has its pair of features and is in radians.
#[test]
fn distances_and_angles_name_their_two_features() {
    let p = Plate::new();
    let Item::Face(hole) = p.hole.item else {
        unreachable!()
    };
    let centre = On {
        body: 0,
        item: Item::Centre(hole),
    };
    let distance = |from: On, to: On, value: f64| {
        dimension(
            Measured::Distance {
                location: Location::Linear,
                from: vec![from],
                to: vec![to],
            },
            value,
        )
    };
    let angle = Measured::Angle {
        from: vec![p.left],
        to: vec![p.front],
    };
    let mut thick = distance(p.bottom, p.top, 10.0);
    thick.limits = Some(Limits::Deviations {
        upper: 0.1,
        lower: -0.1,
    });
    let mut place = distance(p.left, centre, 20.0);
    place.qualifier = Some(Qualifier::Theoretical);
    let mut corner = dimension(angle, FRAC_PI_2);
    corner.qualifier = Some(Qualifier::Auxiliary);
    let root = p.all(
        "distances",
        Pmi {
            dimensions: vec![thick, place, corner],
            ..Pmi::default()
        },
    );
    let pair = |n: &Node| {
        ["FirstFeature", "SecondFeature"].map(|f| {
            let id = n.at("FeatureNominalPairs/FeaturePair").at(f).text.parse();
            feature(&root, id.unwrap()).1.name.clone()
        })
    };
    let (d, n) = characteristic(&root, 0);
    assert_eq!(d.name, "DistanceBetweenCharacteristicDefinition");
    assert_eq!(pair(n), ["PlaneFeatureNominal"; 2]);
    assert_eq!(n.at("AnalysisMode").text, "ONEDIMENSIONAL");
    assert_eq!(n.at("AnalysisVector").point(), [0.0, 0.0, -1.0]);
    assert!(n.find("FeatureNominalIds").is_none());
    let (d, n) = characteristic(&root, 1);
    assert_eq!(d.at("DimensionType").text, "BASIC_OR_TED");
    assert_eq!(pair(n), ["PlaneFeatureNominal", "CylinderFeatureNominal"]);
    assert_eq!(
        n.at("AnalysisVector").point().map(f64::abs),
        [1.0, 0.0, 0.0]
    );
    let (d, n) = characteristic(&root, 2);
    assert_eq!(d.name, "AngleBetweenCharacteristicDefinition");
    assert_eq!(d.at("DimensionType").text, "REFERENCE_OR_AUXILIARY");
    assert_eq!(n.at("TargetValue").number(), FRAC_PI_2);
    assert_eq!(n.at("AnalysisMode").text, "THREEDIMENSIONAL");
    // A plane's normal points out of the material.
    let planes = root.named("PlaneFeatureNominal");
    let bottom = planes.iter().find(|f| f.at("Normal").point()[2] != 0.0);
    assert_eq!(bottom.unwrap().at("Normal").point(), [0.0, 0.0, -1.0]);
}

/// A position with three datums, a common datum and modifiers; equal frames are stated once.
#[test]
fn a_position_refers_to_its_datums_in_order() {
    let p = Plate::new();
    let mut hole = size(Size::Diameter, vec![p.hole], 8.0);
    hole.datum = Some("D".to_owned());
    hole.limits = Some(Limits::Fit {
        deviation: "H".to_owned(),
        grade: "7".to_owned(),
    });
    let common = Compartment(vec![
        DatumRef {
            letters: "B".to_owned(),
            material: None,
        },
        DatumRef {
            letters: "C".to_owned(),
            material: None,
        },
    ]);
    let mut position = tolerance(ToleranceKind::Position, vec![p.hole], 0.2);
    position.name = " Position  1 ".to_owned();
    position.zone = Zone::Diameter;
    position.material = Some(Material::Maximum);
    position.datums = vec![plain("A"), common];
    let mut other = position.clone();
    other.kind = ToleranceKind::Perpendicularity;
    let mut profile = tolerance(ToleranceKind::SurfaceProfile, vec![p.round], 0.3);
    profile.datums = vec![
        plain("A"),
        DatumRef {
            letters: "D".to_owned(),
            material: Some(Material::Least),
        }
        .into(),
    ];
    let root = p.all(
        "position",
        Pmi {
            standard: Some(Standard::Asme2009),
            datums: vec![
                datum("A", vec![p.bottom]),
                datum("B", vec![p.left]),
                datum("C", vec![p.front]),
            ],
            dimensions: vec![hole],
            tolerances: vec![position, other, profile],
            ..Pmi::default()
        },
    );
    let labels: Vec<&str> = root
        .named("DatumLabel")
        .iter()
        .map(|l| l.text.as_str())
        .collect();
    assert_eq!(labels, ["A", "B", "C", "D"]);
    let letters = |datum: &Node| {
        let id = datum.at("DatumDefinitionId").text.parse().unwrap();
        by_id(&root, id).at("DatumLabel").text.clone()
    };
    let (d, n) = characteristic(&root, 0);
    let fit = d.at("LimitsAndFitsSpecification");
    assert_eq!(fit.given("zoneVariance"), Some("HOLE"));
    assert_eq!(
        (&*fit.at("FormVariance").text, &*fit.at("Grade").text),
        ("H", "7")
    );
    let hole = n.at("FeatureNominalIds").ids();
    // The size's datum is the same feature.
    let d_datum = root.named("DatumDefinition")[3];
    assert_eq!(d_datum.at("FeatureNominalIds").ids(), hole);

    let (d, n) = characteristic(&root, 1);
    assert_eq!(n.at("Name").text, "Position 1");
    assert_eq!(n.at("FeatureNominalIds").ids(), hole);
    assert_eq!(d.at("ToleranceValue").text, "0.2");
    assert_eq!(d.at("MaterialCondition").text, "MAXIMUM");
    assert!(d.find("ZoneShape/DiametricalZone").is_some());
    let frame = by_id(&root, d.at("DatumReferenceFrameId").text.parse().unwrap());
    let datums = &frame.at("Datums").children;
    assert_eq!(datums.len(), 2);
    assert_eq!(letters(datums[0].at("SimpleDatum")), "A");
    assert_eq!(datums[0].at("Precedence/PrecedenceEnum").text, "PRIMARY");
    let both: Vec<String> = datums[1]
        .at("CompoundDatum")
        .children
        .iter()
        .map(|c| letters(c.at("SimpleDatum")))
        .collect();
    assert_eq!(both, ["B", "C"]);
    assert_eq!(datums[1].at("Precedence/PrecedenceEnum").text, "SECONDARY");
    let (e, _) = characteristic(&root, 2);
    assert_eq!(
        e.at("DatumReferenceFrameId").text,
        d.at("DatumReferenceFrameId").text
    );
    let (f, _) = characteristic(&root, 3);
    let frame = by_id(&root, f.at("DatumReferenceFrameId").text.parse().unwrap());
    let last = &frame.at("Datums").children[1];
    assert_eq!(last.at("SimpleDatum/MaterialModifier").text, "LEAST");
    assert_eq!(root.named("DatumReferenceFrame").len(), 2);

    let standard = root.at("StandardsDefinitions/Standard");
    assert_eq!(
        standard.at("Organization/StandardsOrganizationEnum").text,
        "ASME"
    );
    assert_eq!(standard.at("Designator").text, "ASME Y14.5-2009");
    assert_eq!(
        root.at("Characteristics/FormalStandardId").text,
        standard.id().to_string()
    );
}

/// Every kind of tolerance is the schema's characteristic of the same meaning.
#[test]
fn every_kind_of_tolerance_has_its_characteristic() {
    use ToleranceKind as K;
    let p = Plate::new();
    let kinds = [
        (K::Straightness, "Straightness"),
        (K::Flatness, "Flatness"),
        (K::Roundness, "Circularity"),
        (K::Cylindricity, "Cylindricity"),
        (K::LineProfile, "LineProfile"),
        (K::SurfaceProfile, "SurfaceProfile"),
        (K::Parallelism, "Parallelism"),
        (K::Perpendicularity, "Perpendicularity"),
        (K::Angularity, "Angularity"),
        (K::Position, "Position"),
        (K::Coaxiality, "Coaxiality"),
        (K::Concentricity, "Concentricity"),
        (K::Symmetry, "Symmetry"),
        (K::CircularRunout, "CircularRunout"),
        (K::TotalRunout, "TotalRunout"),
    ];
    let tolerances = kinds
        .iter()
        .map(|(k, _)| {
            let rim = bodies::edge_at(&p.body, [24.0, 15.0, 10.0]);
            let on = if *k == K::LineProfile {
                edge(rim)
            } else {
                p.hole
            };
            let mut t = tolerance(*k, vec![on], 0.1);
            if !k.takes_no_datums() {
                t.datums = vec![plain("A")];
            }
            t
        })
        .collect();
    let root = p.all(
        "kinds",
        Pmi {
            standard: Some(Standard::Iso1101),
            datums: vec![datum("A", vec![p.bottom])],
            tolerances,
            ..Pmi::default()
        },
    );
    for (k, (kind, name)) in kinds.iter().enumerate() {
        let (d, _) = characteristic(&root, k);
        assert_eq!(d.name, format!("{name}CharacteristicDefinition"));
        assert_eq!(d.at("ToleranceValue").text, "0.1");
        assert_eq!(
            d.find("DatumReferenceFrameId").is_none(),
            kind.takes_no_datums()
        );
    }
    // The line profile is on the hole's rim, in the plane of the rim.
    let (_, n) = characteristic(&root, 4);
    assert_eq!(n.at("Vector").point().map(f64::abs), [0.0, 0.0, 1.0]);
    let (_, n) = feature(&root, n.at("FeatureNominalIds").ids()[0]);
    assert_eq!(n.name, "CircleFeatureNominal");
    assert_eq!(n.at("Location").point(), [20.0, 15.0, 10.0]);
    assert_eq!(root.named("StandardsOrganizationEnum")[0].text, "ISO");
    assert_eq!(
        root.at("StandardsDefinitions/Standard/Designator").text,
        "ISO 1101"
    );
}

/// A composite position and profile keep their lower frames as segments, each with its own
/// value and datums.
#[test]
fn composite_frames_are_segments_of_one_characteristic() {
    let p = Plate::new();
    let chain = |kind: ToleranceKind, zone: Zone| {
        let mut t = tolerance(kind, vec![p.hole], 0.4);
        t.zone = zone;
        t.datums = vec![plain("A"), plain("B")];
        let mut second = t.clone();
        second.value_mm = 0.2;
        second.datums = vec![plain("A")];
        let mut third = t.clone();
        third.value_mm = 0.1;
        third.datums = Vec::new();
        second.lower = vec![third];
        t.lower = vec![second];
        t
    };
    let root = p.all(
        "composite",
        Pmi {
            datums: vec![datum("A", vec![p.bottom]), datum("B", vec![p.left])],
            tolerances: vec![
                chain(ToleranceKind::Position, Zone::Diameter),
                chain(ToleranceKind::SurfaceProfile, Zone::Width),
                chain(ToleranceKind::Symmetry, Zone::Width),
            ],
            ..Pmi::default()
        },
    );
    for (k, part) in ["Position", "Profile", "Symmetry"].iter().enumerate() {
        let (d, _) = characteristic(&root, k);
        assert_eq!(d.at("ToleranceValue").text, "0.4");
        let second = d.at(&format!("SecondCompositeSegment{part}Definition"));
        assert_eq!(second.at("ToleranceValue").text, "0.2");
        assert_ne!(
            second.at("DatumReferenceFrameId").text,
            d.at("DatumReferenceFrameId").text
        );
        let third = d.at(&format!("ThirdCompositeSegment{part}Definition"));
        assert_eq!(third.at("ToleranceValue").text, "0.1");
        assert!(third.find("DatumReferenceFrameId").is_none());
        assert_eq!(second.find("ZoneShape").is_some(), k == 0);
    }
    // The part names no standard, and the document says so.
    let standard = root.at("StandardsDefinitions/Standard");
    let organization = standard.at("Organization/OtherStandardsOrganization");
    assert_eq!(organization.text, "not stated");
}

/// Each shape of datum target is a feature zone of its shape, place and size.
#[test]
fn a_datum_target_has_a_zone_of_its_shape_and_place() {
    let p = Plate::new();
    let at = frame([10.0, 20.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
    let shapes = [
        TargetShape::Point,
        TargetShape::Line { length: 6.0 },
        TargetShape::Circle { diameter: 3.0 },
        TargetShape::CircularCurve { diameter: 4.0 },
        TargetShape::Rectangle {
            length: 8.0,
            width: 2.0,
        },
    ];
    let mut targets: Vec<Target<On>> = shapes
        .iter()
        .enumerate()
        .map(|(k, shape)| Target {
            datum: "A".to_owned(),
            id: (k + 1).to_string(),
            kind: TargetKind::Placed {
                shape: *shape,
                at,
                on: vec![p.bottom],
                movable: (k == 0).then_some([0.0, 0.0, 1.0]),
            },
        })
        .collect();
    targets.push(Target {
        datum: "A".to_owned(),
        id: "6".to_owned(),
        kind: TargetKind::Area(vec![p.bottom]),
    });
    let foot = bodies::edge_at(&p.body, [40.0, 15.0, 0.0]);
    targets.push(Target {
        datum: "A".to_owned(),
        id: "7".to_owned(),
        kind: TargetKind::Curve(vec![edge(foot)]),
    });
    let root = p.all(
        "targets",
        Pmi {
            datums: vec![datum("A", vec![p.bottom])],
            targets,
            ..Pmi::default()
        },
    );
    let ids = root
        .at("DatumDefinitions/DatumDefinition/DatumTargetIds")
        .ids();
    let zones: Vec<&Node> = ids
        .iter()
        .enumerate()
        .map(|(k, id)| {
            let t = by_id(&root, *id);
            assert_eq!(t.at("DatumTargetLabel").text, format!("A{}", k + 1));
            by_id(&root, t.at("TargetZoneId").text.parse().unwrap())
        })
        .collect();
    let names: Vec<&str> = zones.iter().map(|z| z.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "FeatureZonePoint",
            "FeatureZoneCurveLine",
            "FeatureZoneAreaCircular",
            "FeatureZoneCurveCircular",
            "FeatureZoneAreaRectangular",
            "FeatureZoneAreaIrregular",
            "FeatureZoneCurveLine",
        ]
    );
    assert_eq!(zones[0].at("Point").point(), [10.0, 20.0, 0.0]);
    // The target's length runs along y: 3 to either side.
    assert_eq!(zones[1].at("Line/StartPoint").point(), [10.0, 17.0, 0.0]);
    assert_eq!(zones[1].at("Line/EndPoint").point(), [10.0, 23.0, 0.0]);
    assert_eq!(zones[2].at("Circle/Diameter").number(), 3.0);
    assert_eq!(zones[3].at("Circle/Diameter").number(), 4.0);
    let r = zones[4].at("Rectangle");
    let (corner, l, w) = (
        r.at("CornerPoint").point(),
        r.at("LengthDirection").point(),
        r.at("WidthDirection").point(),
    );
    let (length, width) = (r.at("Length").number(), r.at("Width").number());
    assert_eq!((length, width), (8.0, 2.0));
    let middle = [0, 1, 2].map(|i| corner[i] + 0.5 * (length * l[i] + width * w[i]));
    assert!(near(&middle, &[10.0, 20.0, 0.0]), "{middle:?}");
    assert_eq!(by_id(&root, zones[5].at("FaceIds").ids()[0]).name, "Face");
    assert_eq!(by_id(&root, zones[6].at("EdgeIds").ids()[0]).name, "Edge");
    let first = by_id(&root, ids[0]);
    let way = first.at("MovableDatumTarget/DatumTargetTranslationDirection");
    assert_eq!(way.point(), [0.0, 0.0, 1.0]);
    // Only datums and targets: nothing for a standard to hold.
    assert!(root.find("Characteristics").is_none());
}

/// The caller's designators and identifiers stand on the characteristics, datums and targets,
/// and the writer says which number each record has.
#[test]
fn marks_give_requirements_their_designators_and_identifiers() {
    let p = Plate::new();
    let pmi = Pmi {
        datums: vec![datum("A", vec![p.bottom])],
        dimensions: vec![
            size(Size::Diameter, vec![p.hole], 8.0),
            size(Size::Radius, vec![p.round], 5.0),
        ],
        tolerances: vec![tolerance(ToleranceKind::Flatness, vec![p.top], 0.05)],
        targets: vec![Target {
            datum: "A".to_owned(),
            id: "1".to_owned(),
            kind: TargetKind::Area(vec![p.bottom]),
        }],
        ..Pmi::default()
    };
    let mark = |record, designator: &str, k: Option<usize>| Mark {
        record,
        designator: designator.to_owned(),
        uuid: k.map(uuid),
    };
    let marks = vec![
        mark(Record::Dimension(0), "12.1", Some(1)),
        mark(Record::Tolerance(0), "", Some(2)),
        mark(Record::Datum(0), "", Some(3)),
        mark(Record::Target(0), "", Some(4)),
    ];
    let w = p.write(Requirements { pmi, marks }).unwrap();
    let number = |r: Record| w.requirements.iter().find(|x| x.0 == r).unwrap().1;
    let ids = [
        Record::Dimension(0),
        Record::Dimension(1),
        Record::Tolerance(0),
        Record::Datum(0),
        Record::Target(0),
    ]
    .map(number);
    assert_eq!(w.requirements.len(), 5);
    let root = Node::read(&kept("marks", certified(w)));
    let at = ids.map(|id| by_id(&root, id));
    assert_eq!(at[0].name, "DiameterCharacteristicNominal");
    assert_eq!(at[0].at("CharacteristicDesignator/Designator").text, "12.1");
    assert_eq!(
        at[0].at("CharacteristicDesignator/UUID").text,
        uuid(1).as_str()
    );
    assert!(at[1].find("CharacteristicDesignator").is_none());
    assert_eq!(at[2].name, "FlatnessCharacteristicNominal");
    // The third characteristic of the document.
    assert_eq!(at[2].at("CharacteristicDesignator/Designator").text, "3");
    assert_eq!(
        at[2].at("CharacteristicDesignator/UUID").text,
        uuid(2).as_str()
    );
    for (k, name) in [(3, "DatumDefinition"), (4, "DatumTarget")] {
        assert_eq!(at[k].name, name);
        let a = at[k].at("Attributes/AttributeQPId");
        assert_eq!(a.given("name"), Some("PersistentId"));
        assert_eq!(a.at("Value").text, uuid(k).as_str());
    }
}

/// What QIF has no element for is left out by name, and leaves nothing behind.
#[test]
fn what_qif_cannot_say_is_named_and_not_written() {
    let p = Plate::new();
    let mut fit = size(Size::Radius, vec![p.round], 5.0);
    fit.limits = Some(Limits::Fit {
        deviation: "h".to_owned(),
        grade: "6".to_owned(),
    });
    let outer = Location::OuterOuter;
    let distance = dimension(
        Measured::Distance {
            location: outer,
            from: vec![p.hole],
            to: vec![p.left],
        },
        24.0,
    );
    let mut round = tolerance(ToleranceKind::Roundness, vec![p.hole], 0.1);
    round.material = Some(Material::Maximum);
    let mut flat = tolerance(ToleranceKind::Flatness, vec![p.top], 0.1);
    flat.zone = Zone::Diameter;
    let mut vague = tolerance(ToleranceKind::Position, vec![p.hole], 0.1);
    vague.zone = Zone::Unknown;
    let mut form = tolerance(ToleranceKind::Flatness, vec![p.top], 0.1);
    form.datums = vec![plain("A")];
    let mut mixed = tolerance(ToleranceKind::Position, vec![p.hole], 0.1);
    mixed.lower = vec![tolerance(
        ToleranceKind::Perpendicularity,
        vec![p.hole],
        0.05,
    )];
    let section = tolerance(ToleranceKind::LineProfile, vec![p.hole], 0.1);
    let top_edge = bodies::edge_at(&p.body, [40.0, 15.0, 10.0]);
    let foot = bodies::edge_at(&p.body, [40.0, 15.0, 0.0]);
    let pmi = Pmi {
        datums: vec![datum("A", vec![p.bottom])],
        dimensions: vec![
            size(Size::ToroidalMajorRadius, vec![p.hole], 4.0),
            fit,
            distance,
        ],
        tolerances: vec![round, flat, form, mixed, section, vague],
        targets: vec![Target {
            datum: "A".to_owned(),
            id: "1".to_owned(),
            kind: TargetKind::Curve(vec![edge(top_edge), edge(foot)]),
        }],
        ..Pmi::default()
    };
    let w = p.write(of(pmi)).unwrap();
    assert_eq!(
        w.omitted,
        [
            (Record::Target(0), Omission::Target),
            (
                Record::Dimension(0),
                Omission::Size(Size::ToroidalMajorRadius)
            ),
            (Record::Dimension(1), Omission::Fit),
            (Record::Dimension(2), Omission::Location(outer)),
            (Record::Tolerance(0), Omission::Material),
            (Record::Tolerance(1), Omission::Zone),
            (Record::Tolerance(2), Omission::Datums),
            (Record::Tolerance(3), Omission::Composite),
            (Record::Tolerance(4), Omission::SectionPlane),
            (Record::Tolerance(5), Omission::Zone),
        ]
    );
    assert_eq!(w.requirements.len(), 1);
    let root = Node::read(&kept("omitted", certified(w)));
    // Only the datum's own feature.
    assert_eq!(root.at("Features/FeatureNominals").children.len(), 1);
    assert!(root.find("Characteristics").is_none());
}

#[test]
fn a_requirement_that_is_wrong_is_refused_by_name() {
    let p = Plate::new();
    let datums = || vec![datum("A", vec![p.bottom])];
    let with = |d: Dimension<On>| Pmi {
        dimensions: vec![d],
        ..Pmi::default()
    };
    let framed = |c: Vec<Compartment>| {
        let mut t = tolerance(ToleranceKind::Position, vec![p.hole], 0.1);
        t.datums = c;
        Pmi {
            datums: datums(),
            tolerances: vec![t],
            ..Pmi::default()
        }
    };
    let far = On {
        body: 3,
        item: p.hole.item,
    };
    let mut crossed = size(Size::Diameter, vec![p.hole], 8.0);
    crossed.limits = Some(Limits::Deviations {
        upper: -0.1,
        lower: 0.1,
    });
    let mut fit = size(Size::Diameter, vec![p.hole], 8.0);
    fit.limits = Some(Limits::Fit {
        deviation: "Hj".to_owned(),
        grade: "7".to_owned(),
    });
    let moving = |way: [f64; 3]| Pmi {
        datums: datums(),
        targets: vec![Target {
            datum: "A".to_owned(),
            id: "1".to_owned(),
            kind: TargetKind::Placed {
                shape: TargetShape::Point,
                at: frame([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                on: vec![p.bottom],
                movable: Some(way),
            },
        }],
        ..Pmi::default()
    };
    let cases: Vec<(Pmi<On>, &str)> = vec![
        (with(size(Size::Diameter, vec![], 8.0)), "qif_no_items"),
        (
            with(size(Size::Diameter, vec![far], 8.0)),
            "qif_not_written",
        ),
        (with(size(Size::Diameter, vec![p.hole], 0.0)), "qif_value"),
        (
            with(size(Size::Diameter, vec![p.hole], f64::NAN)),
            "qif_value",
        ),
        (with(crossed), "qif_limits"),
        (with(fit), "qif_fit"),
        (framed(vec![plain("Z")]), "qif_unknown_datum"),
        (framed(vec![plain("A"); 4]), "qif_too_many_datums"),
        (framed(vec![Compartment(vec![])]), "qif_unknown_datum"),
        (
            Pmi {
                datums: vec![datum("A B", vec![p.bottom])],
                ..Pmi::default()
            },
            "qif_letters",
        ),
        (
            Pmi {
                datums: vec![datum("A", vec![p.bottom]), datum("A", vec![p.top])],
                ..Pmi::default()
            },
            "qif_datum_twice",
        ),
        (moving([0.0; 3]), "qif_direction"),
        (moving([0.0, f64::NAN, 1.0]), "qif_direction"),
        (moving([f64::INFINITY, 0.0, 1.0]), "qif_direction"),
    ];
    for (pmi, name) in cases {
        let e = p.refused(pmi);
        assert_eq!((e.name(), e.kind()), (name, ErrorKind::Refused));
    }
    let mark = |k| Mark {
        record: Record::Datum(k),
        designator: String::new(),
        uuid: None,
    };
    for (marks, cause) in [
        (vec![mark(1)], RequirementCause::NoSuchRecord),
        (vec![mark(0), mark(0)], RequirementCause::MarkedTwice),
    ] {
        let record = marks[0].record;
        let pmi = Pmi {
            datums: datums(),
            ..Pmi::default()
        };
        let e = p.write(Requirements { pmi, marks }).unwrap_err();
        assert_eq!(e, QifError::Requirement { record, cause });
    }
}

/// The other round surfaces: a cone's angle and wide end, a ball and a ring all the way round,
/// a pin external.
#[test]
fn round_faces_have_their_measures() {
    let f = bodies::tilted();
    let cases = [
        ("cone_feature", bodies::cone(&f, [3.0, 1.0], 4.0), "Cone"),
        ("ball_feature", bodies::ball(&f, 2.5), "Sphere"),
        ("ring_feature", bodies::torus(&f, 5.0, 1.5), "Torus"),
    ];
    for (name, body, kind) in cases {
        let on = body
            .faces()
            .find(|f| !matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let pmi = Pmi {
            tolerances: vec![tolerance(
                ToleranceKind::SurfaceProfile,
                vec![face(on)],
                0.1,
            )],
            ..Pmi::default()
        };
        let part = Part::new(name, vec![Body::new(name, &body)]).requiring(of(pmi));
        let w = run(|cx| write(&document(), &Header::default(), &part, cx)).unwrap();
        let root = Node::read(&kept(name, certified(w)));
        let (_, n) = characteristic(&root, 0);
        let (d, n) = feature(&root, n.at("FeatureNominalIds").ids()[0]);
        assert_eq!(n.name, format!("{kind}FeatureNominal"));
        assert_eq!(d.at("InternalExternal").text, "EXTERNAL");
        let number = |x: &str| d.at(x).number();
        match kind {
            "Cone" => {
                // Radius 1 at the narrow end, 3 at the wide one, 4 apart.
                assert!(near(&[number("Diameter")], &[2.0]));
                assert!(near(&[number("HalfAngle")], &[fmath::atan(0.5)]));
                assert!(near(&[number("LargeEndDistance")], &[4.0]));
                assert_eq!(number("SmallEndDistance"), 0.0);
                assert!(n.find("Sweep").is_none());
                // The axis points to the wide end, which is the frame's origin.
                let (o, z) = (
                    n.at("Axis/AxisPoint").point(),
                    n.at("Axis/Direction").point(),
                );
                let wide = [0, 1, 2].map(|i| o[i] + 4.0 * z[i]);
                let own = f.origin();
                assert!(near(&wide, &[own.x, own.y, own.z]), "{wide:?}");
            }
            "Sphere" => assert_eq!(number("Diameter"), 5.0),
            _ => {
                assert_eq!(number("MajorDiameter"), 10.0);
                assert_eq!(number("MinorDiameter"), 3.0);
            }
        }
        assert!(n.find("LatitudeLongitudeSweep").is_none());
    }
}
