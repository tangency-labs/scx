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
    Unsaid, Written, write,
};
use scx_step::pmi::{
    AffectedPlane, Bound, Compartment, Datum, DatumModifier, DatumRef, Dimension,
    DimensionModifier, Format, General, Item, Limit, Limits, Location, Material, Measured, Note,
    NoteOn, On, PerUnit, Placements, Pmi, Principle, Projection, Qualifier, Range, Record, Runout,
    Size, Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind, ToleranceModifier,
    Zone, ZoneDirection, ZoneWithDatum,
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
        assert!(w.left_out().is_empty(), "{:?}", w.left_out());
        let mm = Node::read(&kept(name, certified(w)));
        let w = self.write_in(LengthUnit::Inch, of(pmi)).unwrap();
        let inch = Node::read(&kept(&format!("inch_{name}"), certified(w)));
        let mut seen = BTreeSet::new();
        same_in_inches(&mm, &inch, &mut seen);
        assert!(seen.contains("XYZ"));
        mm
    }

    /// The document of `pmi` and why each record left out of it is not there.
    fn left(&self, pmi: Pmi<On>) -> (String, Vec<(Record, Omission)>) {
        let w = self.write(of(pmi)).unwrap();
        let left = &w.left_out().requirements;
        let left = left.iter().map(|l| (l.record, l.why.clone())).collect();
        (certified(w), left)
    }

    /// The one name of what is wrong in `pmi`; the strict choice refuses it.
    fn wrong(&self, pmi: Pmi<On>) -> &'static str {
        let e = self.write(of(pmi.clone())).unwrap().refusing_left_out();
        let e = e.unwrap_err();
        assert_eq!((e.name(), e.kind()), ("qif_left_out", ErrorKind::Refused));
        let causes: Vec<_> = self
            .left(pmi)
            .1
            .into_iter()
            .filter_map(|(_, why)| match why {
                Omission::Wrong(cause) => Some(cause.name()),
                _ => None,
            })
            .collect();
        assert_eq!(causes.len(), 1, "{causes:?}");
        causes[0]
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
    DatumRef::new(letters).into()
}

fn dimension(measured: Measured<On>, value: f64) -> Dimension<On> {
    Dimension::new(measured, value)
}

fn size(size: Size, items: Vec<On>, value: f64) -> Dimension<On> {
    dimension(Measured::Size { size, items }, value)
}

fn tolerance(kind: ToleranceKind, items: Vec<On>, value_mm: f64) -> Tolerance<On> {
    Tolerance::new(kind, value_mm, items)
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
    let mut d = size(Size::Diameter, vec![p.hole.clone()], 8.0);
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
            dimensions: vec![size(Size::Radius, vec![p.round.clone()], 5.0)],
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
        let mut t = tolerance(ToleranceKind::Position, vec![p.hole.clone()], value);
        t.zone = Zone::Diameter;
        t.modifiers = vec![Material::Maximum.into()];
        t.datums = vec![plain("A")];
        let mut below = t.clone();
        below.value_mm = lower;
        t.lower = vec![below];
        Pmi {
            datums: vec![datum("A", vec![p.bottom.clone()])],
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
        assert_eq!(p.wrong(zero(value, lower)), "qif_value");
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
    let Item::Face(hole) = p.hole.clone().item else {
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
        from: vec![p.left.clone()],
        to: vec![p.front.clone()],
    };
    let mut thick = distance(p.bottom.clone(), p.top.clone(), 10.0);
    thick.limits = Some(Limits::Deviations {
        upper: 0.1,
        lower: -0.1,
    });
    let mut place = distance(p.left.clone(), centre, 20.0);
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
    let mut hole = size(Size::Diameter, vec![p.hole.clone()], 8.0);
    hole.datum = Some("D".to_owned());
    hole.limits = Some(Limits::Fit {
        deviation: "H".to_owned(),
        grade: "7".to_owned(),
    });
    let common = Compartment::new(vec![DatumRef::new("B"), DatumRef::new("C")]);
    let mut position = tolerance(ToleranceKind::Position, vec![p.hole.clone()], 0.2);
    position.name = " Position  1 ".to_owned();
    position.zone = Zone::Diameter;
    position.modifiers = vec![Material::Maximum.into()];
    position.datums = vec![plain("A"), common];
    let mut other = position.clone();
    other.kind = ToleranceKind::Perpendicularity;
    let mut profile = tolerance(ToleranceKind::SurfaceProfile, vec![p.round.clone()], 0.3);
    profile.datums = vec![
        plain("A"),
        DatumRef {
            modifiers: vec![Material::Least.into()],
            ..DatumRef::new("D")
        }
        .into(),
    ];
    let root = p.all(
        "position",
        Pmi {
            standard: Some(Standard::Asme2009),
            datums: vec![
                datum("A", vec![p.bottom.clone()]),
                datum("B", vec![p.left.clone()]),
                datum("C", vec![p.front.clone()]),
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
                p.hole.clone()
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
            datums: vec![datum("A", vec![p.bottom.clone()])],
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
        let mut t = tolerance(kind, vec![p.hole.clone()], 0.4);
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
            datums: vec![
                datum("A", vec![p.bottom.clone()]),
                datum("B", vec![p.left.clone()]),
            ],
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
                on: vec![p.bottom.clone()],
                movable: (k == 0).then_some([0.0, 0.0, 1.0]),
            },
        })
        .collect();
    targets.push(Target {
        datum: "A".to_owned(),
        id: "6".to_owned(),
        kind: TargetKind::Area(vec![p.bottom.clone()]),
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
            datums: vec![datum("A", vec![p.bottom.clone()])],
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
        datums: vec![datum("A", vec![p.bottom.clone()])],
        dimensions: vec![
            size(Size::Diameter, vec![p.hole.clone()], 8.0),
            size(Size::Radius, vec![p.round.clone()], 5.0),
        ],
        tolerances: vec![tolerance(
            ToleranceKind::Flatness,
            vec![p.top.clone()],
            0.05,
        )],
        targets: vec![Target {
            datum: "A".to_owned(),
            id: "1".to_owned(),
            kind: TargetKind::Area(vec![p.bottom.clone()]),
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

/// Two records of one datum: it has the identifier either of them has, those of both where they
/// differ, and one where they agree. What is toleranced to it stays.
#[test]
fn a_datum_stated_twice_keeps_every_identifier() {
    let p = Plate::new();
    let mut t = tolerance(ToleranceKind::Parallelism, vec![p.top.clone()], 0.05);
    t.datums = vec![plain("A")];
    let pmi = Pmi {
        datums: vec![datum("A", vec![p.bottom.clone()]); 2],
        tolerances: vec![t],
        ..Pmi::default()
    };
    let cases = [
        (vec![(0, 1)], vec![1]),
        (vec![(1, 2)], vec![2]),
        (vec![(0, 1), (1, 2)], vec![1, 2]),
        (vec![(0, 2), (1, 1)], vec![2, 1]),
        (vec![(1, 2), (0, 1)], vec![1, 2]),
        (vec![(0, 1), (1, 1)], vec![1]),
    ];
    for (k, (given, expected)) in cases.into_iter().enumerate() {
        let marks = given
            .iter()
            .map(|(record, id)| Mark {
                record: Record::Datum(*record),
                designator: String::new(),
                uuid: Some(uuid(*id)),
            })
            .collect();
        let pmi = pmi.clone();
        let w = p.write(Requirements { pmi, marks }).unwrap();
        let w = w.refusing_left_out().unwrap();
        assert_eq!(w.requirements.len(), 3);
        assert_eq!(w.requirements[0].1, w.requirements[1].1);
        let root = Node::read(&kept(&format!("twice_{k}"), certified(w)));
        let all = root.at("DatumDefinitions");
        assert_eq!(all.children.len(), 1);
        let attributes = all.at("DatumDefinition/Attributes");
        assert_eq!(attributes.given("n"), Some(&*expected.len().to_string()));
        let ids: Vec<&str> = attributes
            .children
            .iter()
            .map(|a| a.at("Value").text.as_str())
            .collect();
        let expected: Vec<_> = expected.iter().map(|k| uuid(*k)).collect();
        let expected: Vec<&str> = expected.iter().map(|u| u.as_str()).collect();
        assert_eq!(ids, expected);
    }
}

/// A length that is not 0 but would be in the document's unit is left out by name, whatever
/// limits it has, and the strict choice refuses it. The same length has a number in mm.
#[test]
fn a_length_lost_to_zero_is_left_out_by_name() {
    let p = Plate::new();
    let least = f64::from_bits(1);
    let lost = Omission::TooSmall { value: least };
    let hole = |limits: Option<Limits>| {
        let mut d = size(Size::Diameter, vec![p.hole.clone()], least);
        d.limits = limits;
        d
    };
    let fit = Limits::Fit {
        deviation: "H".to_owned(),
        grade: "7".to_owned(),
    };
    let deviations = Limits::Deviations {
        upper: 0.1,
        lower: 0.0,
    };
    let distance = Measured::Distance {
        location: Location::Linear,
        from: vec![p.bottom.clone()],
        to: vec![p.top.clone()],
    };
    let pattern = Measured::Pattern {
        size: Size::Diameter,
        features: vec![vec![p.hole.clone()]],
    };
    let dimensions = vec![
        hole(None),
        hole(Some(fit)),
        hole(Some(deviations)),
        dimension(distance, least),
        dimension(pattern, least),
    ];
    let shapes = [
        TargetShape::Circle { diameter: least },
        TargetShape::CircularCurve { diameter: least },
        TargetShape::Rectangle {
            length: least,
            width: 2.0,
        },
        TargetShape::Rectangle {
            length: 2.0,
            width: least,
        },
    ];
    let named = |k: usize| (k + 1).to_string();
    let targets = shapes
        .iter()
        .enumerate()
        .map(|(k, s)| point_target(&p, &named(k), *s))
        .chain([point_target(&p, "9", TargetShape::Point)])
        .collect();
    let pmi = Pmi {
        datums: vec![datum("A", vec![p.bottom.clone()])],
        dimensions,
        targets,
        ..Pmi::default()
    };
    let w = p.write_in(LengthUnit::Inch, of(pmi.clone())).unwrap();
    let left = w.left_out().requirements.iter();
    let left: Vec<_> = left.map(|l| (l.record, l.why.clone())).collect();
    let expected: Vec<_> = (0..5)
        .map(Record::Dimension)
        .chain((0..4).map(Record::Target))
        .map(|r| (r, lost.clone()))
        .collect();
    assert_eq!(left, expected);
    let e = w.refusing_left_out().unwrap_err();
    assert_eq!((e.name(), e.kind()), ("qif_left_out", ErrorKind::Refused));
    let (text, left) = p.left(pmi);
    assert!(left.is_empty(), "{left:?}");
    let root = Node::read(&text);
    assert_eq!(characteristic(&root, 0).1.at("TargetValue").number(), least);
    // A line's length is only in its ends, which are one place in mm too.
    let line = TargetShape::Line { length: least };
    let pmi = Pmi {
        datums: vec![datum("A", vec![p.bottom.clone()])],
        targets: vec![
            point_target(&p, "1", line),
            point_target(&p, "2", TargetShape::Point),
        ],
        ..Pmi::default()
    };
    assert_eq!(p.left(pmi).1, [(Record::Target(0), lost)]);
}

/// What QIF has no element for is left out by name, and leaves nothing behind.
#[test]
fn what_qif_cannot_say_is_named_and_not_written() {
    let p = Plate::new();
    let mut fit = size(Size::Radius, vec![p.round.clone()], 5.0);
    fit.limits = Some(Limits::Fit {
        deviation: "h".to_owned(),
        grade: "6".to_owned(),
    });
    let outer = Location::OuterOuter;
    let distance = dimension(
        Measured::Distance {
            location: outer,
            from: vec![p.hole.clone()],
            to: vec![p.left.clone()],
        },
        24.0,
    );
    let mut round = tolerance(ToleranceKind::Roundness, vec![p.hole.clone()], 0.1);
    round.modifiers = vec![Material::Maximum.into()];
    let mut flat = tolerance(ToleranceKind::Flatness, vec![p.top.clone()], 0.1);
    flat.zone = Zone::Diameter;
    let mut vague = tolerance(ToleranceKind::Position, vec![p.hole.clone()], 0.1);
    vague.zone = Zone::Unknown;
    let mut form = tolerance(ToleranceKind::Flatness, vec![p.top.clone()], 0.1);
    form.datums = vec![plain("A")];
    let mut mixed = tolerance(ToleranceKind::Position, vec![p.hole.clone()], 0.1);
    mixed.lower = vec![tolerance(
        ToleranceKind::Perpendicularity,
        vec![p.hole.clone()],
        0.05,
    )];
    let section = tolerance(ToleranceKind::LineProfile, vec![p.hole.clone()], 0.1);
    let top_edge = bodies::edge_at(&p.body, [40.0, 15.0, 10.0]);
    let foot = bodies::edge_at(&p.body, [40.0, 15.0, 0.0]);
    let pmi = Pmi {
        datums: vec![
            datum("A", vec![p.bottom.clone()]),
            datum("B", vec![p.top.clone()]),
        ],
        dimensions: vec![
            size(Size::ToroidalMajorRadius, vec![p.hole.clone()], 4.0),
            fit,
            distance,
        ],
        tolerances: vec![round, flat, form, mixed, section, vague],
        targets: vec![Target {
            datum: "B".to_owned(),
            id: "1".to_owned(),
            kind: TargetKind::Curve(vec![edge(top_edge), edge(foot)]),
        }],
        ..Pmi::default()
    };
    let w = p.write(of(pmi)).unwrap();
    let left: Vec<_> = w.left_out().requirements.clone();
    assert_eq!(left[3].items, [p.hole.clone(), p.left.clone()]);
    let left: Vec<_> = left.iter().map(|l| (l.record, l.why.clone())).collect();
    assert_eq!(
        left,
        [
            (Record::Datum(1), Omission::NoTarget),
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
            (Record::Target(0), Omission::Target),
        ]
    );
    assert_eq!(w.requirements.len(), 1);
    let root = Node::read(&kept("omitted", certified(w)));
    // Only the datum's own feature.
    assert_eq!(root.at("Features/FeatureNominals").children.len(), 1);
    assert!(root.find("Characteristics").is_none());
}

#[test]
fn a_requirement_that_is_wrong_is_left_out_by_name() {
    let p = Plate::new();
    let datums = || vec![datum("A", vec![p.bottom.clone()])];
    let with = |d: Dimension<On>| Pmi {
        dimensions: vec![d],
        ..Pmi::default()
    };
    let framed = |c: Vec<Compartment>| {
        let mut t = tolerance(ToleranceKind::Position, vec![p.hole.clone()], 0.1);
        t.datums = c;
        Pmi {
            datums: datums(),
            tolerances: vec![t],
            ..Pmi::default()
        }
    };
    let other = On {
        body: 3,
        item: p.hole.clone().item,
    };
    let mut crossed = size(Size::Diameter, vec![p.hole.clone()], 8.0);
    crossed.limits = Some(Limits::Deviations {
        upper: -0.1,
        lower: 0.1,
    });
    let mut fit = size(Size::Diameter, vec![p.hole.clone()], 8.0);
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
                on: vec![p.bottom.clone()],
                movable: Some(way),
            },
        }],
        ..Pmi::default()
    };
    let far = |shape: TargetShape| {
        let mut out = moving([0.0, 0.0, 1.0]);
        out.targets[0].kind = TargetKind::Placed {
            shape,
            at: frame([-1.7e308, -1.7e308, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            on: vec![p.bottom.clone()],
            movable: None,
        };
        out
    };
    let twice = [plain("A"), plain("A")]
        .into_iter()
        .flat_map(|c| c.references)
        .collect();
    let mut basic = size(Size::Diameter, vec![p.hole.clone()], 8.0);
    basic.qualifier = Some(Qualifier::Theoretical);
    basic.limits = Some(Limits::Deviations {
        upper: 0.1,
        lower: -0.1,
    });
    let mut patterned = dimension(
        Measured::Pattern {
            size: Size::Diameter,
            features: vec![vec![p.hole.clone()], vec![p.round.clone()]],
        },
        8.0,
    );
    patterned.datum = Some("B".to_owned());
    let turned = |value: f64| {
        let (from, to) = (vec![p.left.clone()], vec![p.front.clone()]);
        dimension(Measured::Angle { from, to }, value)
    };
    let Item::Face(top) = p.top.clone().item else {
        unreachable!()
    };
    let middle = On {
        body: 0,
        item: Item::Centre(top),
    };
    let bare = Pmi {
        tolerances: vec![tolerance(
            ToleranceKind::Parallelism,
            vec![p.top.clone()],
            0.1,
        )],
        ..Pmi::default()
    };
    let called = |name: &str| {
        let mut t = tolerance(ToleranceKind::Flatness, vec![p.top.clone()], 0.1);
        t.name = name.to_owned();
        Pmi {
            tolerances: vec![t],
            ..Pmi::default()
        }
    };
    let cases: Vec<(Pmi<On>, &str)> = vec![
        (with(size(Size::Diameter, vec![], 8.0)), "qif_no_items"),
        (
            with(size(Size::Diameter, vec![other], 8.0)),
            "qif_not_written",
        ),
        (
            with(size(Size::Diameter, vec![p.hole.clone()], 0.0)),
            "qif_value",
        ),
        (
            with(size(Size::Diameter, vec![p.hole.clone()], f64::NAN)),
            "qif_value",
        ),
        (with(crossed), "qif_limits"),
        (with(fit), "qif_fit"),
        (framed(vec![plain("Z")]), "qif_unknown_datum"),
        (framed(vec![plain("A"); 4]), "qif_too_many_datums"),
        (framed(vec![Compartment::new(vec![])]), "qif_compartment"),
        (framed(vec![Compartment::new(twice)]), "qif_compartment"),
        (with(basic), "qif_basic_toleranced"),
        (with(patterned), "qif_datum_not_on_a_size"),
        (with(turned(90.0)), "qif_value"),
        (with(turned(0.0)), "qif_value"),
        (
            with(size(Size::Diameter, vec![middle], 8.0)),
            "qif_not_a_cylinder",
        ),
        (bare, "qif_needs_datum"),
        (called("a\u{1}b"), "qif_text"),
        (
            Pmi {
                datums: vec![datum("A B", vec![p.bottom.clone()])],
                ..Pmi::default()
            },
            "qif_letters",
        ),
        (
            Pmi {
                datums: vec![
                    datum("A", vec![p.bottom.clone()]),
                    datum("A", vec![p.top.clone()]),
                ],
                ..Pmi::default()
            },
            "qif_datum_twice",
        ),
        (moving([0.0; 3]), "qif_direction"),
        (moving([0.0, f64::NAN, 1.0]), "qif_direction"),
        (moving([f64::INFINITY, 0.0, 1.0]), "qif_direction"),
        // Its place and its size are numbers, its corner or its end is none.
        (far(TargetShape::Line { length: 1.7e308 }), "qif_value"),
        (
            far(TargetShape::Rectangle {
                length: 1.7e308,
                width: 1.0,
            }),
            "qif_value",
        ),
        (
            far(TargetShape::Rectangle {
                length: 1.0,
                width: 1.7e308,
            }),
            "qif_value",
        ),
    ];
    for (pmi, name) in cases {
        assert_eq!(p.wrong(pmi), name);
    }
    let mark = |k| Mark {
        record: Record::Datum(k),
        designator: String::new(),
        uuid: None,
    };
    let record = Record::Datum;
    for (marks, why) in [
        (vec![mark(1)], QifError::NoSuchRecord { record: record(1) }),
        (
            vec![mark(0), mark(0)],
            QifError::MarkedTwice { record: record(0) },
        ),
    ] {
        let pmi = Pmi {
            datums: datums(),
            ..Pmi::default()
        };
        let e = p.write(Requirements { pmi, marks }).unwrap_err();
        assert_eq!(e, why);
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

/// A point target of the datum `A` on the plate's bottom.
fn point_target(p: &Plate, id: &str, shape: TargetShape) -> Target<On> {
    Target {
        datum: "A".to_owned(),
        id: id.to_owned(),
        kind: TargetKind::Placed {
            shape,
            at: frame([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            on: vec![p.bottom.clone()],
            movable: None,
        },
    }
}

/// A point and a line have their normal from the feature they lie on: on none it would be lost, and
/// they are left out by name. The other shapes state it themselves.
#[test]
fn a_placed_target_keeps_its_normal_or_is_left_out() {
    let p = Plate::new();
    let bare = |id: &str, shape| {
        let mut t = point_target(&p, id, shape);
        if let TargetKind::Placed { on, .. } = &mut t.kind {
            on.clear();
        }
        t
    };
    let round = TargetShape::Circle { diameter: 3.0 };
    let area = TargetShape::Rectangle {
        length: 8.0,
        width: 2.0,
    };
    let pmi = |targets| Pmi {
        datums: vec![datum("A", vec![p.bottom.clone()])],
        targets,
        ..Pmi::default()
    };
    for shape in [TargetShape::Point, TargetShape::Line { length: 6.0 }] {
        let (_, left) = p.left(pmi(vec![bare("1", shape)]));
        assert!(left.contains(&(Record::Target(0), Omission::Target)));
        let (_, left) = p.left(pmi(vec![point_target(&p, "1", shape)]));
        assert_eq!(left, []);
    }
    let own = pmi(vec![bare("1", round), bare("2", area)]);
    let (text, left) = p.left(own.clone());
    assert_eq!(left, []);
    // A target on nothing is named, and read as it was.
    let m = crate::read::read(&text);
    assert_eq!(m.skipped.len(), 2, "{:?}", m.skipped);
    let normal = |t: &Target<On>| match &t.kind {
        TargetKind::Placed { at, on, .. } if on.is_empty() => at.z(),
        other => panic!("{other:?}"),
    };
    let back = &m.requirements.pmi.targets;
    assert_eq!(back.len(), 2);
    for (a, b) in back.iter().zip(&own.targets) {
        assert_eq!(normal(a), normal(b));
    }
}

/// What would say something else without a record left out goes with it, by name, and the
/// document is the one of the records that are left, to the letter.
#[test]
fn what_rests_on_a_record_left_out_goes_with_it() {
    let p = Plate::new();
    let to = |letters: &str| {
        let mut t = tolerance(ToleranceKind::Parallelism, vec![p.top.clone()], 0.1);
        t.datums = vec![plain(letters)];
        t
    };
    let flat = || tolerance(ToleranceKind::Flatness, vec![p.top.clone()], 0.05);
    let (point, none) = (TargetShape::Point, TargetShape::Line { length: 0.0 });
    let bad = Omission::Wrong(RequirementCause::Value { value: 0.0 });
    let sized = |letters: &str, s: Size| {
        let mut d = size(s, vec![p.hole.clone()], 8.0);
        d.datum = Some(letters.to_owned());
        d
    };
    let a = || datum("A", vec![p.bottom.clone()]);
    // One target of two is left: the datum stays with it, the tolerance to the datum goes.
    let some = Pmi {
        datums: vec![a()],
        targets: vec![point_target(&p, "1", point), point_target(&p, "2", none)],
        tolerances: vec![to("A"), flat()],
        ..Pmi::default()
    };
    let some_left = Pmi {
        targets: vec![point_target(&p, "1", point)],
        tolerances: vec![flat()],
        ..some.clone()
    };
    // No target is left: the whole bottom is not the datum.
    let none_left = Pmi {
        targets: vec![point_target(&p, "2", none)],
        ..some.clone()
    };
    // A size with no characteristic takes the datum it states along, but not one that a record
    // states too.
    let ring = Pmi {
        dimensions: vec![sized("B", Size::ToroidalMajorRadius)],
        tolerances: vec![to("B"), flat()],
        ..Pmi::default()
    };
    let stated = Pmi {
        datums: vec![datum("B", vec![p.hole.clone()])],
        ..ring.clone()
    };
    let only_flat = || Pmi {
        tolerances: vec![flat()],
        ..Pmi::default()
    };
    // Letters given to two features: which of them the frame means is not known.
    let twice = Pmi {
        datums: vec![a(), datum("A", vec![p.left.clone()])],
        tolerances: vec![to("A"), flat()],
        ..Pmi::default()
    };
    // Two targets A1.
    let same = Pmi {
        targets: vec![point_target(&p, "1", point), point_target(&p, "1", point)],
        ..some.clone()
    };
    let (d, t, g) = (Record::Datum, Record::Tolerance, Record::Target);
    let radius = Omission::Size(Size::ToroidalMajorRadius);
    let cases = [
        (
            some,
            some_left.clone(),
            vec![(t(0), Omission::DatumTarget), (g(1), bad.clone())],
        ),
        (
            none_left,
            only_flat(),
            vec![
                (d(0), Omission::NoTarget),
                (t(0), Omission::Datum),
                (g(0), bad),
            ],
        ),
        (
            ring,
            only_flat(),
            vec![
                (Record::Dimension(0), radius.clone()),
                (t(0), Omission::Datum),
            ],
        ),
        (
            stated.clone(),
            Pmi {
                dimensions: Vec::new(),
                ..stated
            },
            vec![(Record::Dimension(0), radius)],
        ),
        (
            twice.clone(),
            Pmi {
                datums: vec![a()],
                tolerances: vec![flat()],
                ..twice
            },
            vec![
                (d(1), Omission::Wrong(RequirementCause::DatumTwice)),
                (t(0), Omission::Datum),
            ],
        ),
        (
            same,
            some_left,
            vec![
                (t(0), Omission::DatumTarget),
                (g(1), Omission::Wrong(RequirementCause::TargetTwice)),
            ],
        ),
    ];
    for (k, (given, rest, why)) in cases.into_iter().enumerate() {
        let (text, left) = p.left(given);
        assert_eq!(left, why, "{k}");
        let (rest, left) = p.left(rest);
        assert_eq!(left, [], "{k}");
        assert!(text == rest, "{k}: something is left behind");
        kept(&format!("rests_{k}"), text);
    }
}

/// A distance to a circular feature's centre is a straight one; it is not where both ends are
/// round or none is.
#[test]
fn a_distance_to_a_centre_is_written() {
    let p = Plate::new();
    let to = |from: On, to: On| {
        dimension(
            Measured::Distance {
                location: Location::Centre,
                from: vec![from],
                to: vec![to],
            },
            20.0,
        )
    };
    let root = p.all(
        "centre",
        Pmi {
            dimensions: vec![to(p.left.clone(), p.hole.clone())],
            ..Pmi::default()
        },
    );
    let (_, n) = characteristic(&root, 0);
    assert_eq!(n.name, "DistanceBetweenCharacteristicNominal");
    assert_eq!(n.at("AnalysisVector").point(), [-1.0, 0.0, 0.0]);
    let (_, left) = p.left(Pmi {
        dimensions: vec![
            to(p.left.clone(), p.top.clone()),
            to(p.hole.clone(), p.round.clone()),
        ],
        ..Pmi::default()
    });
    let why = Omission::Location(Location::Centre);
    assert_eq!(
        left,
        [
            (Record::Dimension(0), why.clone()),
            (Record::Dimension(1), why)
        ]
    );
}

/// The numbers of a tolerance in inches allow no less than those in mm.
#[test]
fn a_tolerance_in_inches_allows_what_it_does_in_mm() {
    let p = Plate::new();
    let mut d = size(Size::Diameter, vec![p.hole.clone()], 8.1);
    d.limits = Some(Limits::Deviations {
        upper: 1e-9,
        lower: -1e-9,
    });
    let flat = tolerance(ToleranceKind::Flatness, vec![p.top.clone()], 0.07);
    let pmi = Pmi {
        dimensions: vec![d],
        tolerances: vec![flat],
        ..Pmi::default()
    };
    let w = p.write_in(LengthUnit::Inch, of(pmi)).unwrap();
    let root = Node::read(&kept("never_tighter", certified(w)));
    // In units of 1e-28, from the digits.
    let units = |n: &Node| {
        let (sign, text) = n.text.strip_prefix('-').map_or((1, &*n.text), |t| (-1, t));
        let (whole, part) = text.split_once('.').unwrap_or((text, ""));
        sign * format!("{whole}{part:0<28}").parse::<i128>().unwrap()
    };
    let tenths = 10_i128.pow(27);
    let (d, n) = characteristic(&root, 0);
    let target = units(n.at("TargetValue"));
    let high = 127 * (target + units(d.at("Tolerance/MaxValue")));
    let low = 127 * (target + units(d.at("Tolerance/MinValue")));
    let billionth = 10_i128.pow(19);
    assert!(high >= 5 * (81 * tenths + billionth));
    assert!(low <= 5 * (81 * tenths - billionth));
    let (d, _) = characteristic(&root, 1);
    let zone = units(d.at("ToleranceValue"));
    assert!(127 * zone >= 5 * 7 * tenths / 10);
}

/// Many requirements cost no more each than few.
#[test]
fn a_hundred_thousand_requirements_are_written() {
    let p = Plate::new();
    let n = 50_000;
    let tolerances = (0..n)
        .map(|k| {
            let mut t = tolerance(ToleranceKind::Position, vec![p.hole.clone()], 0.1);
            // Each frame says something else.
            t.datums = vec![plain(&format!("D{k}"))];
            t
        })
        .collect();
    let datums = (0..n).map(|k| datum(&format!("D{k}"), vec![p.bottom.clone()]));
    let pmi = Pmi {
        datums: datums.collect(),
        tolerances,
        ..Pmi::default()
    };
    let w = p.write(of(pmi)).unwrap();
    assert!(w.left_out().is_empty());
    assert_eq!(w.requirements.len(), 2 * n);
}

/// Records of the kinds this writer has no element for are left out by name, each with its items:
/// notes, general tolerances, and the tolerances of the whole part and of the other faces. What
/// stands beside them is written, and the strict choice refuses.
#[test]
fn records_of_other_kinds_are_left_out_by_name() {
    let p = Plate::new();
    let flat = |items| tolerance(ToleranceKind::Flatness, items, 0.1);
    let pmi = Pmi {
        tolerances: vec![flat(vec![p.top.clone()])],
        notes: vec![
            Note::new("deburr", NoteOn::Part),
            Note::new("polish", NoteOn::Items(vec![p.left.clone()])),
            Note::new("lap", NoteOn::Record(Record::Tolerance(0))),
        ],
        general: vec![General::default()],
        overall: vec![flat(Vec::new())],
        unspecified: vec![flat(vec![p.bottom.clone(), p.front.clone()])],
        ..Pmi::default()
    };
    let w = p.write(of(pmi)).unwrap();
    assert_eq!(w.requirements.len(), 1);
    let left = &w.left_out().requirements;
    let got: Vec<_> = left.iter().map(|l| (l.record, l.items.clone())).collect();
    let faces = |all: &[&On]| all.iter().copied().cloned().collect::<Vec<_>>();
    assert_eq!(
        got,
        [
            (Record::Note(0), vec![]),
            (Record::Note(1), faces(&[&p.left])),
            (Record::Note(2), faces(&[&p.top])),
            (Record::General(0), vec![]),
            (Record::Overall(0), vec![]),
            (Record::Unspecified(0), faces(&[&p.bottom, &p.front])),
        ]
    );
    assert!(left.iter().all(|l| l.why == Omission::Kind));
    let e = w.refusing_left_out().unwrap_err();
    assert!(e.to_string().contains("6 requirements"), "{e}");
    assert!(e.to_string().contains("first note 0"), "{e}");
}

/// A dimension or a tolerance that says more than is written of it is left out by the name of
/// what it says. How its numbers are shown is none of that.
#[test]
fn what_a_record_says_beside_its_value_is_not_passed_over() {
    use scx_step::pmi::{FilterKind, FilterLength, FilterParameter, Filtration, GpsFilter};

    let p = Plate::new();
    let base = || {
        let mut t = tolerance(ToleranceKind::Position, vec![p.hole.clone()], 0.2);
        t.zone = Zone::Diameter;
        t.datums = vec![plain("A")];
        t
    };
    let with = |change: &dyn Fn(&mut Tolerance<On>)| {
        let mut t = base();
        change(&mut t);
        t
    };
    let free = || vec![ToleranceModifier::FreeState];
    let length = FilterParameter::Length(FilterLength::from_mm(0.8).unwrap());
    let filter = GpsFilter::new(FilterKind::Gaussian, vec![length]);
    let tolerances = vec![
        (with(&|t| t.non_uniform = true), Unsaid::NonUniformZone),
        (
            with(&|t| {
                t.zone_with_datum = Some(ZoneWithDatum {
                    direction: ZoneDirection::OrientedParallel,
                    datums: vec![plain("A")],
                });
            }),
            Unsaid::ZoneDirection,
        ),
        (
            with(&|t| {
                t.runout = vec![Runout {
                    angle_rad: 0.25,
                    reference: None,
                }];
            }),
            Unsaid::RunoutZone,
        ),
        (
            with(&|t| {
                t.projected = vec![Projection {
                    length_mm: 5.0,
                    offset_mm: None,
                    from: vec![p.top.clone()],
                }];
            }),
            Unsaid::ProjectedZone,
        ),
        (
            with(&|t| {
                t.affected_planes = vec![AffectedPlane::Line {
                    from: [0.0; 3],
                    to: [1.0, 0.0, 0.0],
                }];
            }),
            Unsaid::AffectedPlane,
        ),
        (with(&|t| t.modifiers = free()), Unsaid::ToleranceModifier),
        (
            with(&|t| t.modifiers = vec![Material::Least.into(), Material::Maximum.into()]),
            Unsaid::ToleranceModifier,
        ),
        (
            with(&|t| {
                t.filtration = Filtration::FromFile {
                    file: scx_step::nets::FileId::default(),
                    entity: 46,
                    specifications: [61].into(),
                };
            }),
            Unsaid::Filtration,
        ),
        (
            with(&|t| t.filtration = Filtration::Filters(vec![])),
            Unsaid::Filtration,
        ),
        (
            with(&|t| t.per_unit = Some(PerUnit::Length(25.0))),
            Unsaid::PerUnit,
        ),
        (with(&|t| t.unequal_mm = Some(0.1)), Unsaid::UnequalZone),
        (
            with(&|t| {
                t.modifiers = vec![Material::Maximum.into()];
                t.upper_limit_mm = Some(0.4);
            }),
            Unsaid::UpperLimit,
        ),
        (with(&|t| t.element_sizes = vec![1]), Unsaid::Elements),
        (
            with(&|t| {
                t.datums = vec![
                    DatumRef {
                        modifiers: vec![DatumModifier::Translation],
                        ..DatumRef::new("A")
                    }
                    .into(),
                ];
            }),
            Unsaid::DatumModifier,
        ),
        (
            with(&|t| {
                t.datums = vec![Compartment {
                    references: vec![DatumRef::new("A"), DatumRef::new("B")],
                    modifiers: vec![DatumModifier::Translation],
                }];
            }),
            Unsaid::DatumModifier,
        ),
        (
            with(&|t| {
                t.items = vec![On {
                    body: 0,
                    item: Item::CentreOf(vec![match p.hole.item {
                        Item::Face(f) => f,
                        _ => unreachable!(),
                    }]),
                }];
            }),
            Unsaid::CentreOfFaces,
        ),
        // Of the part's own items the document has none.
        (
            with(&|t| t.items = vec![On::of_part(Item::Construction(0))]),
            Unsaid::PartGeometry,
        ),
        (
            with(&|t| t.items.push(On::of_part(Item::Curve { set: 0, curve: 0 }))),
            Unsaid::PartGeometry,
        ),
        // Of a frame below it, too.
        (
            with(&|t| {
                let mut lower = base();
                lower.filtration = Filtration::Filters(vec![filter.clone()]);
                t.lower = vec![lower];
            }),
            Unsaid::Filtration,
        ),
        (
            with(&|t| {
                let mut lower = base();
                lower.modifiers = free();
                t.lower = vec![lower];
            }),
            Unsaid::ToleranceModifier,
        ),
    ];
    let plain_size = || size(Size::Diameter, vec![p.hole.clone()], 8.0);
    let sized = |change: &dyn Fn(&mut Dimension<On>)| {
        let mut d = plain_size();
        change(&mut d);
        d
    };
    let dimensions = vec![
        (sized(&|d| d.path = vec![p.top.clone()]), Unsaid::Path),
        (sized(&|d| d.value = None), Unsaid::NoValue),
        (sized(&|d| d.bound = Some(Bound::Maximum)), Unsaid::Bound),
        (
            sized(&|d| {
                let upper = Limit {
                    value: 8.1,
                    format: None,
                };
                d.range = Some(Range {
                    upper: Some(upper),
                    ..Range::default()
                });
            }),
            Unsaid::Range,
        ),
        (
            sized(&|d| d.principle = Some(Principle::Envelope)),
            Unsaid::Principle,
        ),
        (
            sized(&|d| d.modifiers = vec![DimensionModifier::Other("between".to_owned())]),
            Unsaid::DimensionModifier,
        ),
        (
            sized(&|d| d.placements = Some(Placements::default())),
            Unsaid::Placements,
        ),
    ];
    let shown = sized(&|d| d.formats.value = Format::of("NR2 1.3"));
    let mut want: Vec<_> = (0..dimensions.len())
        .map(Record::Dimension)
        .zip(dimensions.iter().map(|d| d.1))
        .collect();
    want.extend(
        (0..tolerances.len())
            .map(Record::Tolerance)
            .zip(tolerances.iter().map(|t| t.1)),
    );
    let pmi = Pmi {
        datums: vec![
            datum("A", vec![p.bottom.clone()]),
            datum("B", vec![p.left.clone()]),
        ],
        dimensions: dimensions.into_iter().map(|d| d.0).chain([shown]).collect(),
        tolerances: tolerances
            .into_iter()
            .map(|t| t.0)
            .chain([base()])
            .collect(),
        ..Pmi::default()
    };
    let w = p.write(of(pmi)).unwrap();
    let left = w.left_out().requirements.iter();
    let got: Vec<_> = left.map(|l| (l.record, l.why.clone())).collect();
    let want: Vec<_> = want
        .into_iter()
        .map(|(r, what)| (r, Omission::Unsaid(what)))
        .collect();
    assert_eq!(got, want);
    // The two datums, the size with a format alone, and the plain position.
    assert_eq!(w.requirements.len(), 4);
}

/// A standard of neither ASME nor ISO is named in its own words.
#[test]
fn another_standard_is_named_in_its_own_words() {
    let p = Plate::new();
    let other = |product: &str, edition: Option<&str>| Standard::Other {
        product: product.to_owned(),
        edition: edition.map(str::to_owned),
    };
    for (standard, kind, organization, designator) in [
        (
            other("GOST 2.308", None),
            "OtherStandardsOrganization",
            "GOST 2.308",
            "GOST 2.308",
        ),
        (
            other("ASME Y14.5", Some("ASME Y14.5-2018")),
            "StandardsOrganizationEnum",
            "ASME",
            "ASME Y14.5-2018",
        ),
    ] {
        let pmi = Pmi {
            standard: Some(standard),
            tolerances: vec![tolerance(ToleranceKind::Flatness, vec![p.top.clone()], 0.1)],
            ..Pmi::default()
        };
        let root = Node::read(&certified(p.write(of(pmi)).unwrap()));
        let e = root.at("StandardsDefinitions/Standard");
        assert_eq!(e.at(&format!("Organization/{kind}")).text, organization);
        assert_eq!(e.at("Designator").text, designator);
    }
}
