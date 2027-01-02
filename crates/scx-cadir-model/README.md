# scx-cadir-model

The neutral CAD model of [scx](https://github.com/tangency-labs/scx), a CAD kernel in Rust: plain
data types for bodies, faces, edges and vertices over curves and surfaces, and their JSON form.

It is for programs that hand boundary models to scx or take them from it, or that keep or send such
models themselves. It holds data and no more: there is no kernel in it, nothing is evaluated or
intersected. It depends on the standard library alone.

## Example

```rust
use scx_cadir_model::{Curve, CurveCarrier, Frame, LengthUnit, Model, json};

let circle = CurveCarrier::Circle {
    frame: Frame { origin: [0.0, 0.0, 5.0], axis: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0] },
    radius: 2.5,
};
let model = Model {
    units: LengthUnit::Millimetre,
    tolerance: Some(1e-5),
    description: vec![],
    bodies: vec![],
    regions: vec![],
    shells: vec![],
    faces: vec![],
    loops: vec![],
    coedges: vec![],
    edges: vec![],
    vertices: vec![],
    curves: vec![Curve { id: "rim".into(), carrier: circle }],
    surfaces: vec![],
    sources: vec![],
};
let text = json::write(&model).unwrap();
assert_eq!(json::read(&text).unwrap(), model);
```

## What it holds

- The topology of STEP's boundary models (ISO 10303-42): bodies, regions, shells, faces, loops,
  coedges, edges and vertices, each with a string id and referring to the others by id.
- Lines, conics, NURBS and the analytic surfaces, with placements. A program can put any other kind
  in as `Other`, with its name.
- What a surface was made as, beside its net: a round or a chamfer, an offset, a screw wall.
- The model as JSON text and back. A model that `json::write` takes is read back from its text as
  the same model, every number to the bit.

The types to start from are `Model`, `Face`, `Edge`, `CurveCarrier` and `SurfaceCarrier`; the
functions are `json::write` and `json::read`.

An id may name nothing and a number may be wrong: making a model, or reading one from text, checks
no geometry. `definition::faults` lists definitions whose ids or sizes do not hold together. All
else is for the program that builds bodies from the model; in scx that is
[scx-cadir](https://github.com/tangency-labs/scx/tree/main/crates/scx-cadir).

The model can hold more than scx reads. scx-cadir takes a surface with a definition by its net, and
a curve held by a net that is a line, a circle or an ellipse by that net, and says for each face and
edge what it left out and why. Only a ball patch is read as what it states, a sphere, where its net is
shown to lie on it. Up to 0.11.0 scx-cadir refused these faces and edges by name, and points
multiplied by their weights with them.

A line is `origin + t direction`, and the direction carries the speed. Do not normalise it alone:
the parameters stated on the line would then name other points.

## The two formats

The `format` field of a text names its form.

- `scx-cadir-model/1` is a model with no definitions. A key the reader does not know is ignored.
- `scx-cadir-model/2` is a model that holds a definition, or something that came with them: a curve
  held by a net that is a line, a circle or an ellipse, points multiplied by their weights, sources.
  A key the reader does not know refuses the text.

In both, a kind the reader does not know refuses the text; it does not become `Other`.

`json::write` writes `/1` for every model it can hold and `/2` for the others. `json::read` reads
both.

## Versions

The crate has the version of scx's kernel crates and is published with every release of them, also
when nothing in it changed: 0.3.0 follows 0.1.0. The version says nothing about a text; its `format`
does. While the version is 0.x:

- The structs have public fields and are made by writing them out, so a new field breaks the code
  that does. A new field or a new variant is a new minor version, as any API break in the kernel is.
- A new patch version, 0.N.1 after 0.N.0, changes neither the types nor the text.
- A new field or variant also gets a new format name, and so does a looser rule for which sizes and
  sections make a blend. A reader that does not know the name refuses the text by it.

## More

- [Documentation](https://docs.rs/scx-cadir-model)
- [Source](https://github.com/tangency-labs/scx/tree/main/crates/scx-cadir-model)

Licensed under the Apache License, Version 2.0. `NOTICE` is that of the whole scx repository; some
of the files it names are not in this package.
