# Editable implicit mount in a standalone SolidCraft document

Follow-up to the #229 design discussion. The two authoring modules and graph
tests in ../field-ts are from that draft. The document prototype uses
SolidCraft CLI 0.71.0, Node 22.18 with type stripping and Rust 1.100.
No desktop, external source path or application changes are required.
Create and rebuild stage the document beside its destination and publish
with a hard link after verification. The destination filesystem must support
hard links. An existing path is never replaced.

The author of #484 ran the five tests on Windows with those versions. CI does
not build or run this prototype: it needs Node and solidcraft-cli. The Rust
helper depends on SCX crates only.

From the SCX root, with solidcraft-cli on PATH and fresh output filenames:

~~~sh
cargo build --locked --release --manifest-path prototypes/field-document/Cargo.toml
cargo build --locked --release -p scx-field-eval --example query
node --experimental-strip-types --test prototypes/field-ts/test.mts prototypes/field-document/test.mts
node --experimental-strip-types prototypes/field-document/mount.mts create 0.25 first.sc
solidcraft-cli run --in first.sc --param "scx_gap=0.75 mm" --save changed.sc --quiet
node --experimental-strip-types prototypes/field-document/mount.mts inspect changed.sc
node --experimental-strip-types prototypes/field-document/mount.mts rebuild changed.sc new.sc
solidcraft-cli snapshot new.sc --out new.png --view iso
~~~

The two example bore diameters are 16.5 and 17.5 mm. Change scx_gap
in the design's parameters (0 to 2 mm) and save. The mesh remains the
previous preview until you rebuild. Inspect reports a stale parameter.
Rebuild creates a **new, single-mount document** from that scalar value.
Use this on standalone examples only. It does not migrate other edits,
assembly contents or parameter expressions. Existing files are never replaced.

The mesh persists as an ordinary component. The document property
org.tangency.scx.mount stores an inert recipe, sampling box, leaf diagonal
limit, generator version, component ID, SCFG version and content hashes.
The script regenerates the graph using the versioned mount function.
It never executes embedded code. The recipe has no external dependencies.
Old graph fingerprints become stale. Unknown recipe versions are refused.
An exported OBJ fingerprint ties the recipe to the saved preview. Changes to
exporter formatting may conservatively flag staleness. Hashes detect drift,
not malicious edits to both metadata and model.

The Rust helper checks the cell budget, unresolved leaves, indexed closure,
triangle contacts and one outward shell before emitting the display OBJ.
The saved file must reopen with an identical exported mesh before publication.
These checks cannot certify arbitrary solid topology, fabrication or clearances.
