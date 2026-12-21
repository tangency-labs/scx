# Author a field in TypeScript and inspect it in SolidCraft

The TypeScript builder writes a little-endian SCXF graph. Rust validates it,
binds references and evaluates the math. This example uses an empty registry,
so external references require a different host. The saved graph stays
authoritative. SolidCraft receives a mesh component for inspection. The
document does not embed an editable field or certify clearances.

Use Node 24, the official SolidCraft TypeScript SDK source (tested at
d21b8ee3d8f9cfc32e418bbfa7aebc8fd131c370) and a matching SolidCraft CLI
(tested with 0.68.0). Only load trusted SDK and executable paths. Run from
the SCX root with fresh output directories.

```sh
cargo build --locked --release -p scx-field-eval --example query
cargo build --locked -p scx-hybrid --example preview_obj
node --test prototypes/field-ts/test.mts
sdk=/path/to/solidcraft/typescript/src
cli=/path/to/solidcraft-cli
demo() {
  node --experimental-transform-types prototypes/field-ts/demo.mts \
    "$sdk" "$cli" target/debug/examples/preview_obj "$@"
}
demo /tmp/mount
"$cli" snapshot --in /tmp/mount/r1/preview.sc --out /tmp/mount.png --view iso
demo /tmp/reopened --reopen /tmp/mount/r1/source.scxf
printf '0.25\n0.75\nquit\n' | demo /tmp/versions --interactive
```

The example clips a union of a cylinder and mounting ears to a 5 mm
slab, then subtracts a bore of radius 8 mm plus the selected gap and
two bolt holes. Negative field values are inside. A point at x = 8.5 mm
on the x axis changes from material to void between the two revisions.
The tests check that change against the Rust evaluator.

Each revision saves source.scxf, preview.obj and preview.json. The demo
requires a closed preview with zero unresolved cells before insertion.
Headless mode also saves preview.sc, a snapshot of the session including
earlier components. Hide earlier revisions to inspect overlapping geometry.
Reopening reads inert SCXF and uses the same mount sampling volume.

For an existing desktop with a user-authorized loopback control port,
run `demo /tmp/live --live PORT` with its numeric port. Enter a gap in
millimetres from 0 to 2 per line and finish with `quit`. Each accepted input
appends a component to the active design and fits the view. The desktop must
be able to read the output directory. Live mode never saves the document,
deletes components or undoes edits. The headless path was exercised here.
The desktop attachment still needs an interactive session.

![Mount preview reopened in SolidCraft](../../docs/assets/field-mount.png)
