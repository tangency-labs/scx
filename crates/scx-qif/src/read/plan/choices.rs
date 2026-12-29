// Written for solidcorex. Apache-2.0.
//! The choices in a plan, separate from the decision to use any of them.

mod write;

use std::collections::{BTreeMap, BTreeSet};

use super::{
    At, Definition, Malformed, PlanDocument, ReadError, ReadOptions, Tree, Uuid, Wrong, id,
    xml_space,
};
use crate::read::{Position, Reference, XmlFault, XmlLimit, results};
pub use write::{PlanScope, PlanWriteError};

/// A `QPIdFullReferenceType` identifying a set of rules.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RuleReference {
    /// The instance of the rules, never the identifier of the plan.
    pub item: Uuid,
    /// Where to look, in file order. An empty list leaves the search open.
    pub documents: Vec<Uuid>,
}

/// What the supplied files establish for one rule reference.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct RuleCheck {
    /// The documents that have the rules, in identifier order.
    pub documents: Vec<Uuid>,
    /// All the problems found; none where every wanted copy is there and they agree.
    pub findings: Vec<RuleFinding>,
    /// The numbers of what the rules refer to outside themselves, as a measuring device,
    /// where several documents agree. Each document gives its own numbers, so the copies may
    /// mean different things by one; that is not looked at. Empty for one document, and for
    /// what is named by document identifier (`xId`).
    pub unchecked: Vec<u32>,
}

/// A problem with one particular rule reference.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RuleFinding {
    /// A named document was not supplied.
    MissingDocument(Uuid),
    /// The document identifier is ambiguous.
    RepeatedDocument(Uuid),
    /// The document does not contain this rules instance.
    NoSuchRules(Uuid),
    /// No documents were named and the instance was not found.
    UnknownInstance,
    /// Copies of the same rules instance disagree.
    Conflict,
}

/// A `MeasureEvaluateSpecified` action. A missing list has no entries.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlanAction {
    /// The characteristic items to measure and evaluate.
    pub characteristics: Vec<Reference>,
    /// The preferred method, if stated.
    pub preferred_method: Option<Reference>,
    /// Other methods, in the order given by the action.
    pub alternatives: Vec<Reference>,
    /// The action's preferences, independent of any method's choices.
    pub preferred_resources: Vec<Reference>,
}

/// One definition in `ActionMethods`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ActionMethod {
    /// The QIF element name.
    pub form: String,
    /// Only this method's `ChosenResourceIds`, in order.
    pub chosen_resources: Vec<Reference>,
}

/// What a plan names. Definitions are keyed by this document's numbers.
/// External references keep the other document's identifier and its own number.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PlanChoices {
    /// Rules used to create the plan.
    pub rules_used: Option<RuleReference>,
    /// Rules for subsequent refinement.
    pub rules_to_use: Option<RuleReference>,
    /// Specified measurements in document order, without executing the steps.
    pub actions: Vec<PlanAction>,
    /// All definitions, including methods no action prefers.
    pub methods: BTreeMap<u32, ActionMethod>,
    /// Measurement resources by number, with their QIF element names.
    pub resources: BTreeMap<u32, String>,
}

/// A form retained without interpreting its contents.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum UnreadPlanForm {
    /// A rule body, with its rules instance where given.
    Rule(Option<Uuid>, String),
    /// An action method other than a manual or gage method.
    Method(u32, String),
    /// A measurement resource other than a fixture.
    Resource(u32, String),
    /// Another kind of plan step.
    Step(String),
    /// A part of the plan, or of a method, resource or step that is read otherwise, which may
    /// refer to something: its element name and the method's or resource's number.
    /// [`PlanScope::Dependencies`] still looks at the numbers in it.
    Part(Option<u32>, String),
}

struct Rules {
    instance: Option<Uuid>,
    definition: Definition,
}

/// A checked UTF-8 source and its plan choices. A document with only rules can
/// also be supplied to [check a reference](RuleReference::check).
pub struct PlanFile<'a> {
    tree: Tree<'a>,
    original: PlanDocument,
    choices: PlanChoices,
    rules: Option<Rules>,
    unread: Vec<UnreadPlanForm>,
}

impl PlanFile<'_> {
    /// The original input for [plan resolution](crate::read::PlanReference::resolve).
    /// Read the output again to resolve the edited document.
    #[must_use]
    pub const fn original(&self) -> &PlanDocument {
        &self.original
    }

    /// The two rule roles, actions and definitions, including any edits.
    #[must_use]
    pub const fn choices(&self) -> &PlanChoices {
        &self.choices
    }

    /// What is left uninterpreted, by name. A method or resource stands in the choices all the
    /// same; what a rule, another step or a part refers to does not.
    #[must_use]
    pub fn unread(&self) -> &[UnreadPlanForm] {
        &self.unread
    }
}

impl RuleReference {
    /// Check just this role against the plan file and the other files the caller
    /// supplies. A matching local copy must agree even if only an external copy
    /// was named. With no document list, consider every matching instance.
    /// Agreement compares the XML definition as for a plan. No rule is run, and what the
    /// rules refer to by local number is not looked at ([`RuleCheck::unchecked`]).
    ///
    /// It takes no stop and has no limit of its own: each file is looked up, and each copy
    /// compared once with the first, so the work grows with what is supplied.
    #[must_use]
    pub fn check(&self, here: &PlanFile<'_>, others: &[PlanFile<'_>]) -> RuleCheck {
        let mut wanted: BTreeSet<_> = self.documents.iter().collect();
        let matches = |rules: &Rules| rules.instance.as_ref() == Some(&self.item);
        let mut files = BTreeMap::new();
        for file in std::iter::once(here).chain(others) {
            let key = file.original.document();
            if (self.documents.is_empty() || key == here.original.document())
                && file.rules.as_ref().is_some_and(matches)
            {
                wanted.insert(key);
            }
            files
                .entry(key)
                .and_modify(|f| *f = None)
                .or_insert(Some(file));
        }
        let mut findings = Vec::new();
        if wanted.is_empty() {
            findings.push(RuleFinding::UnknownInstance);
        }
        let mut documents = Vec::new();
        let mut first = None;
        let mut conflict = false;
        for key in wanted {
            match files.get(key) {
                None => findings.push(RuleFinding::MissingDocument(key.clone())),
                Some(None) => findings.push(RuleFinding::RepeatedDocument(key.clone())),
                Some(Some(file)) => {
                    let Some(rules) = file.rules.as_ref().filter(|r| matches(r)) else {
                        findings.push(RuleFinding::NoSuchRules(key.clone()));
                        continue;
                    };
                    documents.push(key.clone());
                    let other = first.get_or_insert(&rules.definition);
                    conflict |= *other != &rules.definition;
                }
            }
        }
        if conflict {
            findings.push(RuleFinding::Conflict);
        }
        let unchecked = match first {
            Some(rules) if !conflict && documents.len() > 1 => {
                rules.outside.iter().copied().collect()
            }
            _ => Vec::new(),
        };
        RuleCheck {
            documents,
            findings,
            unchecked,
        }
    }
}

/// Read the input for a plan edit, retaining the checked XML for untouched parts.
/// Unlike [`plan_document`](super::plan_document), this borrows UTF-8 and counts
/// all QIF elements against the caller's limits. No file or URI is opened.
///
/// It takes no stop. The limits bound this one document, not all that a caller reads.
///
/// # Errors
///
/// [`ReadError`] for an unreadable plan document, a repeated local number,
/// invalid identifier, ambiguous field, or a link of an action or method to a characteristic,
/// method or resource with an assembly path, which QIF gives none there. This is not schema validation.
pub fn plan_file<'a>(text: &'a str, options: &ReadOptions) -> Result<PlanFile<'a>, ReadError> {
    if text.len() > options.limits.bytes {
        return Err(ReadError::Xml {
            at: Position::START,
            fault: XmlFault::Limit(XmlLimit::Bytes),
        });
    }
    let tree = Tree::read_with(text, &options.limits, xml_space, |_, _| true)?;
    let root = tree.root();
    let read = || {
        let mut unread = Vec::new();
        tree.by_id()?;
        let original = super::document(root)?;
        let external = results::others(root)?;
        let mut choices = PlanChoices::default();
        if let Some(plan) = root.only("Plan")? {
            choices.read_plan(plan, &external, &mut unread)?;
        }
        if let Some(resources) = root.only("MeasurementResources")? {
            resources.only("Fixtures")?;
            for group in resources.children().filter(|g| g.name() != "Version") {
                for resource in group.children() {
                    let key = resource.id()?;
                    if group.name() != "Fixtures" || resource.name() != "Fixture" {
                        unread.push(UnreadPlanForm::Resource(key, resource.name().to_owned()));
                    }
                    for part in resource.children().filter(|p| p.name() == "LocationId") {
                        unread.push(UnreadPlanForm::Part(Some(key), part.name().to_owned()));
                    }
                    choices.resources.insert(key, resource.name().to_owned());
                }
            }
        }
        let rules = if let Some(at) = root.only("Rules")? {
            let instance = super::instance(at)?;
            for form in at.children().filter(|c| c.name() != "Version") {
                let mut note = |name: &str| {
                    unread.push(UnreadPlanForm::Rule(instance.clone(), name.to_owned()));
                };
                if form.name() != "FeatureRules" || !form.has_children() {
                    note(form.name());
                    continue;
                }
                for group in form.children() {
                    if matches!(group.name(), "IfThenElseFeatureRules" | "MaxFeatureRules") {
                        for body in group.children() {
                            note(body.name());
                        }
                    } else {
                        note(group.name());
                    }
                }
            }
            Some(Rules {
                instance,
                definition: super::definition(at, &external)?,
            })
        } else {
            None
        };
        Ok((original, choices, rules, unread))
    };
    let (original, choices, rules, unread) = read().map_err(|w| tree.place(w))?;
    Ok(PlanFile {
        tree,
        original,
        choices,
        rules,
        unread,
    })
}

fn rule(at: At<'_, '_>) -> Result<RuleReference, Wrong> {
    let item = at
        .only("ItemQPId")?
        .ok_or_else(|| at.wrong(Malformed::Missing("ItemQPId")))?
        .uuid()?;
    let documents = at
        .children()
        .filter(|c| c.name() == "DocumentQPId")
        .map(At::uuid)
        .collect::<Result<_, _>>()?;
    Ok(RuleReference { item, documents })
}

fn reference(at: At<'_, '_>, external: &BTreeMap<u32, Uuid>) -> Result<Reference, Wrong> {
    // Taken for a plain number, it could be edited or selected as another thing than it names.
    for path in ["asmPathId", "asmPathXId"] {
        if at.given(path).is_some() {
            return Err(at.wrong(Malformed::Attribute(path)));
        }
    }
    let local = id(at.text()).ok_or_else(|| at.wrong(Malformed::Id))?;
    let Some(target) = at.given("xId") else {
        return Ok(Reference {
            document: None,
            id: local,
        });
    };
    let document = external
        .get(&local)
        .ok_or_else(|| at.wrong(Malformed::Missing("ExternalQIFDocument")))?;
    Ok(Reference {
        document: Some(document.clone()),
        id: id(target).ok_or_else(|| at.wrong(Malformed::Id))?,
    })
}

fn list(
    at: At<'_, '_>,
    name: &'static str,
    external: &BTreeMap<u32, Uuid>,
) -> Result<Vec<Reference>, Wrong> {
    let Some(group) = at.only(name)? else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for entry in group.children() {
        if entry.name() != "Id" {
            return Err(entry.wrong(Malformed::Missing("Id")));
        }
        out.push(reference(entry, external)?);
    }
    if out.is_empty() {
        return Err(group.wrong(Malformed::Missing("Id")));
    }
    Ok(out)
}

impl PlanChoices {
    fn read_plan(
        &mut self,
        plan: At<'_, '_>,
        external: &BTreeMap<u32, Uuid>,
        unread: &mut Vec<UnreadPlanForm>,
    ) -> Result<(), Wrong> {
        self.rules_used = plan.only("RulesUsedQPId")?.map(rule).transpose()?;
        self.rules_to_use = plan.only("RulesToUseQPId")?.map(rule).transpose()?;
        for part in plan.children().filter(|p| {
            !matches!(
                p.name(),
                "Version" | "RulesUsedQPId" | "RulesToUseQPId" | "ActionMethods"
            ) && !p.name().ends_with("PlanRoot")
        }) {
            unread.push(UnreadPlanForm::Part(None, part.name().to_owned()));
        }
        for method in plan
            .only("ActionMethods")?
            .into_iter()
            .flat_map(At::children)
        {
            let key = method.id()?;
            let form = method.name().to_owned();
            if !matches!(
                method.name(),
                "ManualMeasureFeatureMethod" | "GageMeasureFeatureMethod"
            ) {
                unread.push(UnreadPlanForm::Method(key, form.clone()));
            }
            for part in method
                .children()
                .filter(|p| p.name() != "ChosenResourceIds")
            {
                unread.push(UnreadPlanForm::Part(Some(key), part.name().to_owned()));
            }
            let chosen_resources = list(method, "ChosenResourceIds", external)?;
            self.methods.insert(
                key,
                ActionMethod {
                    form,
                    chosen_resources,
                },
            );
        }
        let mut pending: Vec<_> = plan
            .children()
            .filter(|c| c.name().ends_with("PlanRoot"))
            .collect();
        while let Some(step) = pending.pop() {
            match step.name() {
                part @ ("WorkInstructionIds" | "Attributes") => {
                    unread.push(UnreadPlanForm::Part(None, part.to_owned()));
                }
                "MeasureEvaluateSpecified" => {
                    let characteristics = list(step, "CharacteristicItemIds", external)?;
                    if characteristics.is_empty() {
                        return Err(step.wrong(Malformed::Missing("CharacteristicItemIds")));
                    }
                    for part in step.children().filter(|p| {
                        !matches!(
                            p.name(),
                            "CharacteristicItemIds"
                                | "PreferredActionMethodId"
                                | "AlternativeActionMethodIds"
                                | "PreferredResourceIds"
                        )
                    }) {
                        unread.push(UnreadPlanForm::Part(None, part.name().to_owned()));
                    }
                    self.actions.push(PlanAction {
                        characteristics,
                        preferred_method: step
                            .only("PreferredActionMethodId")?
                            .map(|r| reference(r, external))
                            .transpose()?,
                        alternatives: list(step, "AlternativeActionMethodIds", external)?,
                        preferred_resources: list(step, "PreferredResourceIds", external)?,
                    });
                }
                "SequenceNumber" | "Predecessors" | "NumberOfSteps" => {}
                name if name.ends_with("PlanRoot")
                    || matches!(
                        name,
                        "Steps"
                            | "NumberedPlanElement"
                            | "Step"
                            | "StepsWithPredecessors"
                            | "StepWithPredecessors"
                            | "OrderedActionGroup"
                            | "UnorderedActionGroup"
                            | "PartiallyOrderedActionGroup"
                            | "PickSomeActionGroup"
                            | "OneOfActionGroup"
                    ) =>
                {
                    let start = pending.len();
                    pending.extend(step.children());
                    if let Some(children) = pending.get_mut(start..) {
                        children.reverse();
                    }
                }
                name => unread.push(UnreadPlanForm::Step(name.to_owned())),
            }
        }
        Ok(())
    }
}
