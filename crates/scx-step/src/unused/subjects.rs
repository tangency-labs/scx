// Written for solidcorex. Apache-2.0.
//! Which record a linking record is about.
//!
//! A link names the record it says something of, and that record does not name the link: the
//! approval's date names the approval, the usage of a face names the shape aspect. So a net that
//! has the approval or the aspect has to be told of the link ([`Links::about`]).
//!
//! [`SUBJECTS`] has the kinds whose one attribute, or two, says so: the `items` of an assignment, the
//! `definition` of a property or of a usage of an item, what has the name, the role or the style,
//! and the first (`relating`) end of a relationship, with the attributes in the order of the
//! schema. The association of a drawn callout with the tolerance or the aspect it shows is of the
//! callout: else what is on that aspect would bring the whole drawing.
//!
//! A kind that is not here is a record like any other: it brings what it refers to and nothing
//! brings it, so it is a net of its own where it holds an unused record.

use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_p21::{Instance, Param};

/// A place of the attributes, and the kinds that name their subject there.
struct Place {
    /// Among all the attributes of a simple instance.
    all: &'static [usize],
    /// Among those of the kind's own record in a complex instance, where the record has it: the
    /// others inherit it, and it stands in the record of the kind they have it from.
    own: &'static [usize],
    /// The kinds.
    kinds: &'static [&'static str],
}

/// The kinds that link, and where each names what it is about.
pub(crate) struct Links(HashMap<&'static str, &'static Place, FixedState>);

impl Links {
    pub(crate) fn new() -> Self {
        let mut links = HashMap::with_hasher(FixedState);
        links.extend(
            SUBJECTS
                .iter()
                .flat_map(|p| p.kinds.iter().map(move |k| (*k, p))),
        );
        Self(links)
    }

    /// The parameters of `e` that name what it is about: none where it is no link.
    pub(crate) fn about<'e>(&self, e: &'e Instance) -> impl Iterator<Item = &'e Param> {
        let complex = e.is_complex();
        e.records().iter().flat_map(move |r| {
            let place = self.0.get(r.name.as_str());
            let at = place.map_or(&[][..], |p| if complex { p.own } else { p.all });
            at.iter().filter_map(|i| r.params.get(*i))
        })
    }
}

const SUBJECTS: &[Place] = &[
    // The two halves of a relation that is a record of its own: a REQUIREMENT_ASSIGNMENT has the
    // requirement in one, and what it is assigned to in the other.
    Place {
        all: &[0],
        own: &[],
        kinds: &[
            "ANALYSIS_ITEM",
            "ASSIGNED_ANALYSIS",
            "ASSIGNED_REQUIREMENT",
            "CURRENT_CHANGE_ELEMENT_ASSIGNMENT",
            "EVIDENCE",
            "PREVIOUS_CHANGE_ELEMENT_ASSIGNMENT",
            "REQUIREMENT_ASSIGNED_OBJECT",
            "SATISFIED_REQUIREMENT",
            "SATISFYING_ITEM",
            "SOURCED_REQUIREMENT",
            "SOURCE_FOR_REQUIREMENT",
        ],
    },
    Place {
        all: &[0],
        own: &[],
        kinds: &[
            "KINEMATIC_PROPERTY_DEFINITION_REPRESENTATION",
            "MATERIAL_PROPERTY_REPRESENTATION",
            "SHAPE_DEFINITION_REPRESENTATION",
        ],
    },
    Place {
        all: &[0],
        own: &[0],
        kinds: &[
            "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION",
            "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION",
            "PROPERTY_DEFINITION_REPRESENTATION",
            "SHAPE_ASPECT_RELATIONSHIP_REPRESENTATION_ASSOCIATION",
        ],
    },
    Place {
        all: &[1],
        own: &[],
        kinds: &[
            "COLLECTION_ASSIGNMENT",
            "HASH_BASED_V5_UUID_ATTRIBUTE",
            "UUID_ATTRIBUTE_WITH_APPROXIMATE_LOCATION",
            "V4_UUID_ATTRIBUTE",
            "V5_UUID_ATTRIBUTE",
        ],
    },
    Place {
        all: &[1],
        own: &[0],
        kinds: &[
            "APPLIED_ACTION_ASSIGNMENT",
            "APPLIED_ACTION_REQUEST_ASSIGNMENT",
            "APPLIED_APPROVAL_ASSIGNMENT",
            "APPLIED_CERTIFICATION_ASSIGNMENT",
            "APPLIED_CONTRACT_ASSIGNMENT",
            "APPLIED_DESCRIPTION_TEXT_ASSIGNMENT",
            "APPLIED_DIRECTED_ACTION_ASSIGNMENT",
            "APPLIED_EFFECTIVITY_ASSIGNMENT",
            "APPLIED_GROUP_ASSIGNMENT",
            "APPLIED_INEFFECTIVITY_ASSIGNMENT",
            "APPLIED_NAME_ASSIGNMENT",
            "APPLIED_POSITION_IN_ORGANIZATION_ASSIGNMENT_GROUP_ASSIGNMENT",
            "APPLIED_POSITION_IN_ORGANIZATION_GROUP_ASSIGNMENT",
            "APPLIED_PROJECT_GROUP_NAME_ASSIGNMENT",
            "APPLIED_SECURITY_CLASSIFICATION_ASSIGNMENT",
            "BREAKDOWN_ELEMENT_GROUP_ASSIGNMENT",
            "CC_DESIGN_APPROVAL",
            "CC_DESIGN_CERTIFICATION",
            "CC_DESIGN_CONTRACT",
            "CC_DESIGN_SECURITY_CLASSIFICATION",
            "CHANGE_GROUP_ASSIGNMENT",
            "CONFIGURED_EFFECTIVITY_ASSIGNMENT",
            "DOCUMENT_IDENTIFIER_ASSIGNMENT",
            "FROZEN_ASSIGNMENT",
            "MESSAGE_CONTENTS_ASSIGNMENT",
            "PRODUCT_CONCEPT_FEATURE_CATEGORY_USAGE",
            "PRODUCT_DEFINITION_GROUP_ASSIGNMENT",
            "PRODUCT_GROUP_ATTRIBUTE_ASSIGNMENT",
            "RULE_SUPERSEDED_ASSIGNMENT",
        ],
    },
    Place {
        all: &[1],
        own: &[1],
        kinds: &[
            "AGGREGATE_ID_ATTRIBUTE",
            "APPROVAL_DATE_TIME",
            "APPROVAL_PERSON_ORGANIZATION",
            "CONTEXT_DEPENDENT_ACTION_METHOD_RELATIONSHIP",
            "CONTEXT_DEPENDENT_ACTION_RELATIONSHIP",
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
            "DATA_QUALITY_DEFINITION_RELATIONSHIP",
            "DATA_QUALITY_DEFINITION_REPRESENTATION_RELATIONSHIP",
            "DESCRIPTION_ATTRIBUTE",
            "DOCUMENT_REPRESENTATION_TYPE",
            "ID_ATTRIBUTE",
            "NAME_ATTRIBUTE",
            "PRODUCT_DATA_AND_DATA_QUALITY_RELATIONSHIP",
            "ROLE_ASSOCIATION",
            "UUID_ATTRIBUTE",
        ],
    },
    Place {
        all: &[2],
        own: &[],
        kinds: &[
            "ANGLE_DIRECTION_REFERENCE",
            "ANNOTATION_OCCURRENCE_ASSOCIATIVITY",
            "AP242_ASSIGNMENT_OBJECT_RELATIONSHIP",
            "APPLIED_CLASSIFICATION_ASSIGNMENT_RELATIONSHIP",
            "APPLIED_DESCRIPTION_TEXT_ASSIGNMENT_RELATIONSHIP",
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT_RELATIONSHIP",
            "ASSEMBLY_SHAPE_CONSTRAINT_ITEM_RELATIONSHIP",
            "ASSEMBLY_SHAPE_JOINT_ITEM_RELATIONSHIP",
            "CHAIN_BASED_GEOMETRIC_ITEM_SPECIFIC_USAGE",
            "CHAIN_BASED_ITEM_IDENTIFIED_REPRESENTATION_USAGE",
            "CHANGE_COMPOSITION_RELATIONSHIP",
            "CHARACTERISTIC_DATA_COLUMN_HEADER_LINK",
            "CHARACTERIZED_CHAIN_BASED_ITEM_WITHIN_REPRESENTATION",
            "COMPONENT_FEATURE_RELATIONSHIP",
            "CONCEPT_FEATURE_RELATIONSHIP_WITH_CONDITION",
            "CONFIGURATION_ITEM_HIERARCHICAL_RELATIONSHIP",
            "CONNECTIVITY_DEFINITION_ITEM_RELATIONSHIP",
            "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP",
            "CONTACT_FEATURE_DEFINITION_FIT_RELATIONSHIP",
            "CONTACT_FEATURE_FIT_RELATIONSHIP",
            "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM",
            "DEFAULT_MODEL_GEOMETRIC_VIEW",
            "DEFINITIONAL_REPRESENTATION_RELATIONSHIP",
            "DEFINITIONAL_REPRESENTATION_RELATIONSHIP_WITH_SAME_CONTEXT",
            "DIMENSION_CALLOUT_COMPONENT_RELATIONSHIP",
            "DIMENSION_CALLOUT_RELATIONSHIP",
            "DIMENSION_CURVE_TERMINATOR_TO_PROJECTION_CURVE_ASSOCIATIVITY",
            "DOCUMENT_PRODUCT_EQUIVALENCE",
            "EXPLICIT_PROCEDURAL_GEOMETRIC_REPRESENTATION_ITEM_RELATIONSHIP",
            "EXPLICIT_PROCEDURAL_REPRESENTATION_ITEM_RELATIONSHIP",
            "EXPLICIT_PROCEDURAL_REPRESENTATION_RELATIONSHIP",
            "EXPLICIT_PROCEDURAL_SHAPE_REPRESENTATION_RELATIONSHIP",
            "FACE_SHAPE_REPRESENTATION_RELATIONSHIP",
            "FEATURE_COMPONENT_RELATIONSHIP",
            "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP",
            "FLAT_PATTERN_PLY_REPRESENTATION_RELATIONSHIP",
            "GEOMETRIC_ITEM_SPECIFIC_USAGE",
            "GLOBAL_ASSIGNMENT",
            "HIDDEN_ELEMENT_OVER_RIDING_STYLED_ITEM",
            "IMPLICIT_EXPLICIT_POSITIONED_SKETCH_RELATIONSHIP",
            "ITEM_LINK_MOTION_RELATIONSHIP",
            "KINEMATIC_LINK_REPRESENTATION_ASSOCIATION",
            "LINK_MOTION_RELATIONSHIP",
            "MAKE_FROM_FEATURE_RELATIONSHIP",
            "MATERIAL_PROPERTY",
            "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP",
            "MODEL_GEOMETRIC_VIEW",
            "NEAR_POINT_RELATIONSHIP",
            "OBSERVATION_RELATIONSHIP",
            "OVER_RIDING_STYLED_ITEM",
            "PARTIAL_DOCUMENT_WITH_STRUCTURED_TEXT_REPRESENTATION_ASSIGNMENT",
            "PRODUCT_DEFINITION_SHAPE",
            "PRODUCT_GROUP_RELATIONSHIP",
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
            "RIGHT_TO_USAGE_ASSOCIATION",
            "SHAPE_ASPECT_ASSOCIATIVITY",
            "SHAPE_ASPECT_DERIVING_RELATIONSHIP",
            "SHAPE_DEFINING_RELATIONSHIP",
            "SHAPE_FEATURE_DEFINITION_ELEMENT_RELATIONSHIP",
            "SHAPE_FEATURE_DEFINITION_FIT_RELATIONSHIP",
            "SHAPE_FEATURE_DEFINITION_RELATIONSHIP",
            "SHAPE_FEATURE_FIT_RELATIONSHIP",
            "SHAPE_REPRESENTATION_RELATIONSHIP",
            "SINGLE_PROPERTY_IS_DEFINITION",
            "STATE_DEFINITION_TO_STATE_ASSIGNMENT_RELATIONSHIP",
            "TASK_ELEMENT_RELATIONSHIP",
            "TASK_METHOD_RELATIONSHIP",
            "TASK_METHOD_VERSION_RELATIONSHIP",
            "TESSELLATED_CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP",
            "USAGE_ASSOCIATION",
            "VARIATIONAL_CURRENT_REPRESENTATION_RELATIONSHIP",
            "VERIFICATION_RELATIONSHIP",
        ],
    },
    Place {
        all: &[2],
        own: &[0],
        kinds: &[
            "APPLIED_ACTION_METHOD_ASSIGNMENT",
            "APPLIED_CLASSIFICATION_ASSIGNMENT",
            "APPLIED_DATE_AND_TIME_ASSIGNMENT",
            "APPLIED_DATE_ASSIGNMENT",
            "APPLIED_DOCUMENT_REFERENCE",
            "APPLIED_DOCUMENT_USAGE_CONSTRAINT_ASSIGNMENT",
            "APPLIED_EVENT_OCCURRENCE_ASSIGNMENT",
            "APPLIED_IDENTIFICATION_ASSIGNMENT",
            "APPLIED_ORGANIZATIONAL_PROJECT_ASSIGNMENT",
            "APPLIED_ORGANIZATION_ASSIGNMENT",
            "APPLIED_PERSON_AND_ORGANIZATION_ASSIGNMENT",
            "APPLIED_STATE_OBSERVED_ASSIGNMENT",
            "APPLIED_STATE_TYPE_ASSIGNMENT",
            "APPLIED_TIME_INTERVAL_ASSIGNMENT",
            "CC_DESIGN_DATE_AND_TIME_ASSIGNMENT",
            "CC_DESIGN_PERSON_AND_ORGANIZATION_ASSIGNMENT",
            "CC_DESIGN_SPECIFICATION_REFERENCE",
            "CHARACTERIZED_ITEM_WITHIN_REPRESENTATION",
            "CLASS_USAGE_EFFECTIVITY_CONTEXT_ASSIGNMENT",
            "CONFIGURED_EFFECTIVITY_CONTEXT_ASSIGNMENT",
            "IDRM_CLASSIFICATION_ASSIGNMENT",
        ],
    },
    Place {
        all: &[2],
        own: &[1],
        kinds: &["STYLED_ITEM"],
    },
    Place {
        all: &[2],
        own: &[2],
        kinds: &[
            "ACTION_DIRECTIVE_RELATIONSHIP",
            "ACTION_METHOD_RELATIONSHIP",
            "ACTION_PROPERTY",
            "ACTION_PROPERTY_REPRESENTATION",
            "ACTION_RELATIONSHIP",
            "ACTION_RESOURCE_RELATIONSHIP",
            "ACTION_RESOURCE_REQUIREMENT_RELATIONSHIP",
            "ANNOTATION_OCCURRENCE_RELATIONSHIP",
            "APPROVAL_RELATIONSHIP",
            "ASCRIBABLE_STATE_RELATIONSHIP",
            "ASSIGNMENT_OBJECT_RELATIONSHIP",
            "CHARACTERIZED_OBJECT_RELATIONSHIP",
            "CLASSIFICATION_ASSIGNMENT_RELATIONSHIP",
            "CONCEPT_FEATURE_RELATIONSHIP",
            "CONFIGURATION_ITEM_RELATIONSHIP",
            "DESCRIPTION_TEXT_ASSIGNMENT_RELATIONSHIP",
            "DOCUMENT_PRODUCT_ASSOCIATION",
            "DOCUMENT_RELATIONSHIP",
            "DRAUGHTING_CALLOUT_RELATIONSHIP",
            "EVENT_OCCURRENCE_RELATIONSHIP",
            "EXTERNALLY_DEFINED_ITEM_RELATIONSHIP",
            "EXTERNAL_IDENTIFICATION_ASSIGNMENT_RELATIONSHIP",
            "EXTERNAL_SOURCE_RELATIONSHIP",
            "GENERAL_PROPERTY_RELATIONSHIP",
            "GENERIC_PROPERTY_RELATIONSHIP",
            "GEOMETRIC_TOLERANCE_RELATIONSHIP",
            "GROUP_RELATIONSHIP",
            "IDENTIFICATION_ASSIGNMENT_RELATIONSHIP",
            "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
            "MEASURE_QUALIFICATION",
            "ORGANIZATIONAL_PROJECT_RELATIONSHIP",
            "ORGANIZATION_RELATIONSHIP",
            "PROCESS_PRODUCT_ASSOCIATION",
            "PROCESS_PROPERTY_ASSOCIATION",
            "PRODUCT_CATEGORY_RELATIONSHIP",
            "PRODUCT_CONCEPT_FEATURE_ASSOCIATION",
            "PRODUCT_CONCEPT_RELATIONSHIP",
            "PRODUCT_DEFINITION_OCCURRENCE_RELATIONSHIP",
            "PROPERTY_DEFINITION",
            "PROPERTY_DEFINITION_RELATIONSHIP",
            "REPRESENTATION_ITEM_RELATIONSHIP",
            "REPRESENTATION_RELATIONSHIP",
            "RESOURCE_PROPERTY",
            "RESOURCE_PROPERTY_REPRESENTATION",
            "SHAPE_ASPECT_RELATIONSHIP",
            "STATE_OBSERVED_RELATIONSHIP",
            "STATE_TYPE_RELATIONSHIP",
            "TIME_INTERVAL_RELATIONSHIP",
        ],
    },
    Place {
        all: &[3],
        own: &[],
        kinds: &[
            "ADDITIVE_MANUFACTURING_BUILD_PLATE_RELATIONSHIP",
            "ADDITIVE_MANUFACTURING_SETUP_RELATIONSHIP",
            "ADDITIVE_MANUFACTURING_SETUP_WORKPIECE_RELATIONSHIP",
            "ADDITIVE_MANUFACTURING_SUPPORT_STRUCTURE_GEOMETRY_RELATIONSHIP",
            "ALTERNATIVE_SOLUTION_RELATIONSHIP",
            "BREAKDOWN_ELEMENT_USAGE",
            "COLLECTION_RELATIONSHIP",
            "COLLECTION_VERSION_RELATIONSHIP",
            "COLLECTION_VERSION_SEQUENCE_RELATIONSHIP",
            "DEFINITIONAL_PRODUCT_DEFINITION_USAGE",
            "DESIGN_MAKE_FROM_RELATIONSHIP",
            "ENVELOPE_RELATIONSHIP",
            "FUNCTIONAL_ELEMENT_USAGE",
            "GEOMETRIC_MODEL_ELEMENT_RELATIONSHIP",
            "MESSAGE_RELATIONSHIP",
            "PAIR_REPRESENTATION_RELATIONSHIP",
            "PHYSICAL_ELEMENT_USAGE",
            "PRODUCT_DEFINITION_USAGE_RELATIONSHIP",
            "PRODUCT_MATERIAL_COMPOSITION_RELATIONSHIP",
            "REQUIREMENT_VIEW_DEFINITION_RELATIONSHIP",
            "RISK_PERCEPTION_RELATIONSHIP",
            "RISK_RELATIONSHIP",
            "SUPPLIED_PART_RELATIONSHIP",
            "SYSTEM_ELEMENT_USAGE",
            "ZONE_ELEMENT_USAGE",
        ],
    },
    Place {
        all: &[3],
        own: &[0],
        kinds: &[
            "APPLIED_ATTRIBUTE_CLASSIFICATION_ASSIGNMENT",
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT",
            "ATTRIBUTE_LANGUAGE_ASSIGNMENT",
            "INSTANCE_USAGE_CONTEXT_ASSIGNMENT",
            "MULTI_LANGUAGE_ATTRIBUTE_ASSIGNMENT",
            "SAME_AS_EXTERNAL_ITEM_ASSIGNMENT",
        ],
    },
    Place {
        all: &[3],
        own: &[3],
        kinds: &[
            "CONTRACT_RELATIONSHIP",
            "DATA_EQUIVALENCE_DEFINITION_RELATIONSHIP",
            "DATA_EQUIVALENCE_DEFINITION_REPRESENTATION_RELATIONSHIP",
            "EFFECTIVITY_RELATIONSHIP",
            "EXPERIENCE_TYPE_RELATIONSHIP",
            "GENERAL_PROPERTY_ASSOCIATION",
            "LOCATION_RELATIONSHIP",
            "LOCATION_REPRESENTATION_ASSIGNMENT",
            "PERSON_TYPE_DEFINITION_RELATIONSHIP",
            "POSITION_IN_ORGANIZATION_RELATIONSHIP",
            "PRODUCT_DATA_AND_DATA_EQUIVALENCE_RELATIONSHIP",
            "PRODUCT_DEFINITION_FORMATION_RELATIONSHIP",
            "PRODUCT_DEFINITION_RELATIONSHIP",
            "PRODUCT_DEFINITION_RELATIONSHIP_RELATIONSHIP",
            "PRODUCT_RELATIONSHIP",
            "QUALIFICATION_TYPE_RELATIONSHIP",
            "VERSIONED_ACTION_REQUEST_RELATIONSHIP",
        ],
    },
    Place {
        all: &[4],
        own: &[],
        kinds: &[
            "DRAUGHTING_MODEL_ITEM_ASSOCIATION",
            "DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_EXTERNAL_IMAGE_PLACEMENT",
            "DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER",
        ],
    },
    Place {
        all: &[5],
        own: &[0],
        kinds: &[
            "APPLIED_EXPERIENCE_ASSIGNMENT",
            "APPLIED_EXPERIENCE_TYPE_ASSIGNMENT",
            "APPLIED_LOCATION_ASSIGNMENT",
            "APPLIED_LOCATION_REPRESENTATION_ASSIGNMENT",
            "APPLIED_ORGANIZATION_TYPE_ASSIGNMENT",
            "APPLIED_PERSON_TYPE_ASSIGNMENT",
            "APPLIED_PERSON_TYPE_DEFINITION_ASSIGNMENT",
            "APPLIED_POSITION_IN_ORGANIZATION_ASSIGNMENT",
            "APPLIED_POSITION_IN_ORGANIZATION_TYPE_ASSIGNMENT",
            "APPLIED_QUALIFICATION_TYPE_ASSIGNMENT",
            "PMI_REQUIREMENT_ITEM_ASSOCIATION",
        ],
    },
    Place {
        all: &[5],
        own: &[],
        kinds: &["MECHANICAL_DESIGN_REQUIREMENT_ITEM_ASSOCIATION"],
    },
    Place {
        all: &[6],
        own: &[],
        kinds: &["CONNECTION_ZONE_INTERFACE_PLANE_RELATIONSHIP"],
    },
    Place {
        all: &[7],
        own: &[],
        kinds: &[
            "ASSEMBLY_GROUP_COMPONENT_DEFINITION_PLACEMENT_LINK",
            "LINEAR_ARRAY_COMPONENT_DEFINITION_LINK",
        ],
    },
    Place {
        all: &[9],
        own: &[],
        kinds: &["MATED_PART_RELATIONSHIP"],
    },
    Place {
        all: &[12],
        own: &[0],
        kinds: &["ORGANIZATIONAL_ADDRESS", "PERSONAL_ADDRESS"],
    },
    Place {
        all: &[12, 14],
        own: &[],
        kinds: &["PERSON_AND_ORGANIZATION_ADDRESS"],
    },
];

#[cfg(test)]
mod tests {
    use super::*;

    fn about(e: &Instance) -> Vec<u64> {
        let links = Links::new();
        links.about(e).filter_map(Param::as_ref_id).collect()
    }

    #[test]
    fn each_kind_has_one_place() {
        assert!(SUBJECTS.iter().all(|p| p.kinds.is_sorted()));
        let kinds = SUBJECTS.iter().map(|p| p.kinds.len()).sum();
        assert_eq!(Links::new().0.len(), kinds);
        // A name that AP242 does not have would never be met.
        let editions = super::super::editions::Editions::new();
        let mut kinds = SUBJECTS.iter().flat_map(|p| p.kinds);
        assert!(kinds.all(|k| editions.of(k).is_some()));
    }

    /// A simple instance has the inherited attributes first; a complex one has them in the record
    /// of the kind that declares them.
    #[test]
    fn a_subject_is_found_in_both_forms() {
        use scx_p21::Record;
        let text = || Param::Str(String::new());
        let ends = [text(), text(), Param::Ref(1), Param::Ref(2)];
        let simple = Instance::simple("SHAPE_REPRESENTATION_RELATIONSHIP", ends.to_vec());
        assert_eq!(about(&simple), [1]);
        let complex = Instance::complex(vec![
            Record::new("REPRESENTATION_RELATIONSHIP", ends.to_vec()),
            Record::new("SHAPE_REPRESENTATION_RELATIONSHIP", Vec::new()),
        ]);
        assert_eq!(about(&complex), [1]);
        let group = Param::Ref(3);
        let styled = Instance::complex(vec![
            Record::new("APPLIED_GROUP_ASSIGNMENT", vec![Param::Ref(4)]),
            Record::new("GROUP_ASSIGNMENT", vec![group.clone()]),
        ]);
        assert_eq!(about(&styled), [4]);
        let simple = Instance::simple("APPLIED_GROUP_ASSIGNMENT", vec![group, Param::Ref(4)]);
        assert_eq!(about(&simple), [4]);
        assert!(about(&Instance::simple("PERSON", ends.to_vec())).is_empty());
    }
}
