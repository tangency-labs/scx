// Written for solidcorex. Apache-2.0.
//! The common frame of the features (FE1): parameters as canonical records, the contract at
//! exit, and errors as data with their step. The truths are the record format's own laws
//! (one spelling per value, every prefix refused) and the contract's verdict on testkit
//! bodies whose validity is known by construction.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, Done, NoTrace, Report, Scratch, Settings};
use scx_brep::{Brep, Changes, Document};
use scx_check::{Breach, Contacts, ContractError};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_prismatic::{
    Canonical, Cause, Caused, Feature, FeatureError, ParamError, Params, Stage, StepName, exit,
};
use scx_record::{ReadError, Record, Sink, Source, Tag, WriteError};
use scx_testkit::bodies::{Kind, generate};

/// A made-up feature's parameters: a count, two lengths and a flag.
#[derive(Debug, Clone, PartialEq)]
struct Hole {
    count: u32,
    radius: f64,
    depth: f64,
    through: bool,
}

impl Record for Hole {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        w.u32(self.count);
        w.f64(self.radius)?;
        w.f64(self.depth)?;
        w.bool(self.through);
        Ok(())
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        Ok(Self {
            count: r.u32()?,
            radius: r.f64()?,
            depth: r.f64()?,
            through: r.bool()?,
        })
    }
}

impl Params for Hole {
    const FEATURE: Feature = Feature::Hole;
}

/// The same bytes read as another feature's parameters.
#[derive(Debug, Clone, PartialEq)]
struct Pocket(Hole);

impl Record for Pocket {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.0.put(w)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        Hole::take(r).map(Self)
    }
}

impl Params for Pocket {
    const FEATURE: Feature = Feature::Pocket;
}

fn hole() -> Hole {
    Hole {
        count: 3,
        radius: 2.5,
        depth: 7.0,
        through: true,
    }
}

#[test]
fn equal_parameters_have_equal_bytes_and_unequal_ones_differ() {
    let a = Canonical::of(&hole()).unwrap();
    assert_eq!(a, Canonical::of(&hole()).unwrap());
    for other in [
        Hole { count: 4, ..hole() },
        Hole {
            radius: 2.5000000000000004,
            ..hole()
        },
        Hole {
            depth: 8.0,
            ..hole()
        },
        Hole {
            through: false,
            ..hole()
        },
    ] {
        assert_ne!(a, Canonical::of(&other).unwrap(), "{other:?}");
    }
    // The feature is in the key: the same fields as another feature are another record.
    assert_ne!(a, Canonical::of(&Pocket(hole())).unwrap());
    // Every bit is kept: the two zeros are two spellings (a missed reuse, never a wrong one).
    let z = |r| {
        Canonical::of(&Hole {
            radius: r,
            ..hole()
        })
        .unwrap()
    };
    assert_ne!(z(0.0), z(-0.0));
}

#[test]
fn bytes_are_the_header_the_feature_and_the_fields() {
    let c = Canonical::of(&hole()).unwrap();
    let b = c.bytes();
    assert_eq!(&b[..4], b"SCXF");
    assert_eq!(u16::from_le_bytes([b[4], b[5]]), scx_record::FORMAT_VERSION);
    assert_eq!(b[6], Feature::Hole.code());
    // 4 magic + 2 version + 1 tag + 4 count + 8 + 8 + 1 flag.
    assert_eq!(b.len(), 4 + 2 + 1 + 4 + 8 + 8 + 1);
    assert_eq!(Canonical::feature(b).unwrap(), Feature::Hole);
}

#[test]
fn decode_inverts_encode_and_reencodes_to_the_same_bytes() {
    let c = Canonical::of(&hole()).unwrap();
    let back: Hole = Canonical::decode(c.bytes()).unwrap();
    assert_eq!(back, hole());
    assert_eq!(Canonical::of(&back).unwrap(), c);
}

#[test]
fn every_prefix_and_every_extension_is_refused() {
    let c = Canonical::of(&hole()).unwrap();
    let b = c.bytes();
    for n in 0..b.len() {
        let e = Canonical::decode::<Hole>(&b[..n]).unwrap_err();
        assert!(matches!(e, ParamError::Read(_)), "prefix {n}: {e}");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
    let mut longer = b.to_vec();
    longer.push(0);
    assert!(matches!(
        Canonical::decode::<Hole>(&longer),
        Err(ParamError::Read(_))
    ));
}

/// Bytes that decode are the bytes their parameters encode to: a hole's sizes its shape does
/// not have, and a through hole's depth, are written as zero and read as nothing else.
#[test]
fn no_two_records_name_one_hole() {
    use scx_prismatic::{Depth, Hole, Shape};
    let simple = Shape::Simple { diameter: 5.0 };
    let bored = Shape::Counterbore {
        diameter: 5.5,
        bore_diameter: 10.0,
        bore_depth: 3.0,
    };
    let sunk = Shape::Countersink {
        diameter: 6.0,
        sink_diameter: 12.0,
        angle: 90.0,
    };
    for shape in [simple, bored, sunk] {
        for depth in [Depth::Through, Depth::Blind(7.0)] {
            let hole = Hole {
                at: scx_num::frame::Frame::WORLD,
                shape,
                depth,
            };
            let c = Canonical::of(&hole).unwrap();
            assert_eq!(Canonical::decode::<Hole>(c.bytes()).unwrap(), hole);
            for i in 6..c.bytes().len() {
                for flip in [0x01, 0x40, 0x80, 0xff] {
                    let mut other = c.bytes().to_vec();
                    other[i] ^= flip;
                    if let Ok(back) = Canonical::decode::<Hole>(&other) {
                        let again = Canonical::of(&back).unwrap();
                        assert_eq!(again.bytes(), other, "byte {i} by {flip:#x} of {hole:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn another_features_record_and_a_bad_header_are_refused() {
    let c = Canonical::of(&hole()).unwrap();
    let e = Canonical::decode::<Pocket>(c.bytes()).unwrap_err();
    assert_eq!(
        e,
        ParamError::Feature {
            found: Feature::Hole,
            expected: Feature::Pocket
        }
    );
    assert_eq!(e.name(), "wrong_feature");
    let mut bad = c.bytes().to_vec();
    bad[0] = b'X';
    assert!(Canonical::decode::<Hole>(&bad).is_err());
    let mut unknown = c.bytes().to_vec();
    unknown[6] = 200;
    assert!(Canonical::feature(&unknown).is_err());
}

#[test]
fn a_number_that_is_not_finite_is_refused_on_write() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let e = Canonical::of(&Hole {
            depth: bad,
            ..hole()
        })
        .unwrap_err();
        assert!(matches!(e, ParamError::Write(_)));
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
}

#[test]
fn feature_tags_agree_both_ways() {
    let mut seen = Vec::new();
    for code in 0..=u8::MAX {
        if let Some(f) = Feature::from_code(code) {
            assert_eq!(f.code(), code);
            assert_eq!(Feature::from_name(Tag::name(f)), Some(f));
            assert!(!seen.contains(&Tag::name(f)));
            seen.push(Tag::name(f));
        }
    }
    assert_eq!(seen.len(), 5);
}

fn finished(kind: Kind, seed: u64) -> Brep {
    generate(kind, seed, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(body: Brep, contacts: Contacts) -> Result<scx_prismatic::Featured, FeatureError> {
    let doc = Document::with_resolution(body.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    exit(
        Feature::Pattern,
        Done::new(body, Changes::default(), Report::<Cause>::empty(5)),
        &mut cx,
        contacts,
    )
}

#[test]
fn exit_proves_a_body_that_keeps_the_contract_and_passes_the_rest_through() {
    for kind in [
        Kind::Block,
        Kind::Prism,
        Kind::Holed,
        Kind::Cavity,
        Kind::Cylinder,
    ] {
        let body = finished(kind, 2);
        let out = run(body.clone(), Contacts::Refused).unwrap();
        assert!(out.body.body().same_content(&body), "{kind:?}");
        assert!(out.changes.is_empty());
        assert_eq!(out.report.work, 5);
    }
}

#[test]
fn exit_is_deterministic() {
    let body = finished(Kind::Holed, 1);
    let a = run(body.clone(), Contacts::Refused).unwrap();
    let b = run(body, Contacts::Refused).unwrap();
    assert!(a.body.body().same_content(b.body.body()));
}

#[test]
fn exit_refuses_a_body_that_breaks_the_contract_naming_the_step() {
    // A sheet finishes (it is a valid record) but bounds no material.
    let e = run(finished(Kind::QuadSheet, 0), Contacts::Refused).unwrap_err();
    assert_eq!(e.step(), StepName::new(Feature::Pattern, Stage::Contract));
    assert!(matches!(
        e,
        FeatureError::Contract {
            cause: ContractError::Broken(Breach::FaceNotBounding { .. }),
            ..
        }
    ));
    assert_eq!(e.kind(), ErrorKind::Refused);
    assert_eq!(e.name(), "face_not_bounding");
    assert_eq!(
        e.to_string(),
        "pattern (contract): face_not_bounding (refused)"
    );
}

#[test]
fn contacts_are_the_features_choice() {
    // Two blocks sharing one corner vertex: refused by Manifold, admitted by the default.
    let body = generate_touching();
    assert!(run(body.clone(), Contacts::Refused).is_ok());
    let e = run(body, Contacts::Manifold).unwrap_err();
    assert!(matches!(
        e,
        FeatureError::Contract {
            cause: ContractError::Broken(Breach::VertexNotManifold { pieces: 2, .. }),
            ..
        }
    ));
}

fn generate_touching() -> Brep {
    scx_testkit::bodies::corner_touch(0, false)
        .unwrap()
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[test]
fn errors_carry_their_step_and_read_kind_and_name_from_the_cause() {
    let step = StepName::new(Feature::ToNext, Stage::Boolean);
    let op: FeatureError = FeatureError::Op {
        step,
        cause: Cause::new(ErrorKind::Exhausted, "budget"),
    };
    assert_eq!(op.step(), step);
    assert_eq!(op.kind(), ErrorKind::Exhausted);
    assert_eq!(op.name(), "budget");
    assert_eq!(op.to_string(), "to_next (boolean): budget (exhausted)");

    let params: FeatureError = FeatureError::Params {
        step: StepName::new(Feature::Hole, Stage::Params),
        cause: ParamError::Feature {
            found: Feature::Pocket,
            expected: Feature::Hole,
        },
    };
    assert_eq!(params.step().stage, Stage::Params);
    assert_eq!(params.kind(), ErrorKind::Refused);
    let _: &dyn std::error::Error = &params;

    // A feature's own cause enum plugs in through `Caused`.
    #[derive(Debug, Clone, PartialEq)]
    enum Mine {
        Gone,
    }
    impl Caused for Mine {
        fn kind(&self) -> ErrorKind {
            ErrorKind::Unsupported
        }
        fn name(&self) -> &'static str {
            "gone"
        }
    }
    let mine: FeatureError<Mine> = FeatureError::Op {
        step,
        cause: Mine::Gone,
    };
    assert_eq!(mine.kind(), ErrorKind::Unsupported);
    assert_eq!(mine.name(), "gone");
}
