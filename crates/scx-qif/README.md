# scx-qif

Writes a part's model and requirements as a QIF 3.0 document (ISO 23952:2020), the XML format that
joins a model, what is required of it and what was measured, and reads each of the three from one.

## What it handles

- One part in mm or inches, with its surfaces, curves, vertices, edges, loops, faces, shells and
  bodies.
- Persistent identifiers, handed in by the caller. The kernel makes none.
- A note of what was left out, and a typed refusal where the document cannot hold the body.
- The part's dimensions and tolerances as requirements. One that says more than the output can hold
  is left out and named.
- The measured lengths and angles of a document, in mm and radians, each with its verdict and the
  requirement it answers. Each result set keeps its own report number and plan reference.
  The plan can be in this file or named by an instance identifier and an optional list of
  document identifiers. The reader never fetches a plan.
- Resolving a result set's plan reference against QIF documents supplied by the caller.
  A missing document and conflicting copies of the plan are reported separately.
- The rules used to make a plan and those intended for refinement. A specified measurement
  keeps its preferred method, alternatives and preferred resources. Each method keeps the
  resources it names. The application decides which rules and resources to use.
- The part of a document of any system: its bodies, built and checked by
  [scx-step](../scx-step/README.md), their persistent identifiers and its requirements. What is not
  read, or what the document leaves open, is named.

It writes no measured results.

## Main entry points

- `write`: a `Part` to `Written`.
- `read::results`: the measured values of a document.
- `read::item_document`: index the characteristic items of each document on hand. Call
  `Results::resolve_external_items` with those indexes to check the document QPId, item
  number and kind for each external measurement reference. A missing or repeated document,
  a missing item and a different kind give distinct answers. The report stays unchanged.
  A measurement the reader could not read has no answer here: look at `Results::skipped` too.
- `read::plan_document`: read each available document once. Call `PlanReference::resolve`
  with the result document's identifier and the documents to search. Include the result
  document itself for a reference to `ThisFile`. With no document list the resolver looks
  for the instance in all supplied documents. With a list it requires every named copy.
  Copies that agree may still mean different things by one local number: the answer names
  those numbers (`unchecked`).
- `read::plan_file`: borrow a UTF-8 document for inspection or a fixture edit.
  `original()` gives the resolver its input as read. On each rule reference, call
  `check` with this file and the other files supplied by the caller. A local copy
  must agree with the named copies, and the local numbers that agreeing copies share are
  named (`unchecked`) as for a plan. `unread()` names opaque rule bodies, other
  measurement methods and resources, unhandled steps, and parts such as work instructions.
- `read::model`: its part, with its bodies and requirements.
- `Header`, `Part`, `Body`, `LengthUnit`: what to write.
- `Uuid`, `Identified`, `EntityId`: the persistent identifiers.
- `QifError`, `LeftOut`, `LostIdentifier`: the typed refusals and notes.

## Changing a fixture

For a `MeasureEvaluateSpecified` action, inspect `file.choices()` and call
`file.set_fixture(method_id, index, fixture_id)` to change one local choice.
The index starts at zero. `file.write(PlanScope::WholeDocument)` keeps even an
unused fixture. `PlanScope::Dependencies` follows the action's characteristic
items, preferences and alternatives, then the chosen resources of those methods.
An unused method cannot keep a fixture in this selection.

Selection covers a single plan with local characteristic items, manual and gage
methods and fixtures. It refuses unsupported dependencies, including external
numeric links and rules for choosing measurement equipment. Rule references
still name the supplied documents. No rule is evaluated and no document is fetched.
A selection that would keep a link to something left out is refused.

A change is refused where the root has a `Signature` child in QIF's own namespace. Other
signatures, such as one in the XML signature namespace, are not recognized: they are written
as they were and no longer fit. Look for those yourself before an edit.

The document and the plan keep their identifiers through an edit. Results that name the
plan would find the edited one, so give both new identifiers before you use it beside the
original.

## Devices and processes in results

For an 8 mm diameter, the characteristic item may permit devices 41 and 42 while a
reading of 8.01 mm names only 42 and manufacturing process 71. `read::results` gives
the caller three independent links within that document.

| Field | QIF source | Target |
|---|---|---|
| `measurement.requirement.permitted_devices` | Item's `MeasurementDeviceIds` | `DeviceId` in `MeasurementResources/MeasurementDevices` |
| `measurement.used_devices` | Reading's `MeasurementDeviceIds` | `DeviceId` in the same table |
| `measurement.manufacturing_process` | Reading's `ManufacturingProcessId` | `ProcessId` in `ManufacturingProcessTraceabilities` |

The device lists keep the local targets in file order. A missing list gives `None`.
An empty list gives `Some(vec![])` and `ResourceError::EmptyList`, since QIF 3.0
requires at least one entry in a present list. Neither identifies a device. Even
when the item permits only one device, the reader never infers its use.

`Skipped::Resource` gives the set, measurement, role and reason for each problem.
A number with the wrong kind of target and one with no target are distinct. So is a
number that any second QIF element of the document has, read here or not and also inside
an element of another namespace: such a link is
left out. External references are reported without following them. Only XML's white
space may stand round a number. A bad entry leaves the other local links, value and
verdict intact. Readings that share an item each get its list: past the limit on
these copies, a reading has none and says so (`ResourceError::Limit`).

These reasons are given for links that a reading or its item asks for. A wrong or
repeated number in a table that no link asks for, and a list's `n`, are not checked.
Malformed XML, text beside elements and the reader's limits still end the read. The
application decides suitability.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-p21](../scx-p21/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-brep](../scx-brep/README.md) and [scx-step](../scx-step/README.md), and on the outside crate
  quick-xml.
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-qif.md). This page is generated and may lag behind the source.
