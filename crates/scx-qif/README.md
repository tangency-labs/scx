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
- The part of a document of any system: its bodies, built and checked by
  [scx-step](../scx-step/README.md), their persistent identifiers and its requirements. What is not
  read, or what the document leaves open, is named.

It writes no measured results.

## Main entry points

- `write`: a `Part` to `Written`.
- `read::results`: the measured values of a document.
- `read::model`: its part, with its bodies and requirements.
- `Header`, `Part`, `Body`, `LengthUnit`: what to write.
- `Uuid`, `Identified`, `EntityId`: the persistent identifiers.
- `QifError`, `LeftOut`, `LostIdentifier`: the typed refusals and notes.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-p21](../scx-p21/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-brep](../scx-brep/README.md) and [scx-step](../scx-step/README.md), and on the outside crate
  quick-xml.
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-qif.md). This page is generated and may lag behind the source.
