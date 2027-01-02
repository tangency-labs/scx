# scx-step

Imports and exports STEP: solids, sheets and assemblies, with the product data that travels with
them.

## What it handles

- Reading AP203, AP214 and AP242 files through [scx-p21](../scx-p21/README.md), and writing AP242.
- Solids and sheets on planes, cylinders, cones, spheres, tori, B-spline, revolved and extruded
  surfaces. A spline surface that is proved to be an analytic one is built as that.
- Solids a file gives only by their construction: blocks, cylinders, cones, spheres, tori and
  wedges, plane areas or faces extruded or revolved, discs and rings swept along lines and circular
  arcs that follow one another without a corner, moved, mirrored or scaled copies of a solid, and the
  trees of a `CSG_SOLID`: the union, the intersection and the difference of any of these and of
  solids given by their faces, which half spaces may cut. A tree has at most `MAX_TREE_NODES` nodes,
  and at most `MAX_TREE_DEPTH` operations or copies each done on what the one before gives, which do
  at most `MAX_TREE_WORK` together. An area whose own numbers show that it meets its axis at a point
  gives a solid that touches itself there, with a note. One that is only nearer to its axis than the
  document tells apart is refused, as is a ring whose hole is that small.
  `Built::source_solid` keeps the primitive or sweep such a body was made from, in the frame of its
  part: a block's three lengths, for example. Of a tree with operations, or a copy, it keeps the
  last operation or copy. A sweep names its area, face or directrix by entity id, an operation or a copy what
  it is made of, so keep the `Exchange` to look that up. `ProductTree::placements_of` gives the
  places of the body in the assembly.
- By default the writer writes the faces of a solid. For a block, cylinder, cone, sphere,
  torus or wedge, `WriteOptions::with_primitive(part, body, source.solid)` asks for a
  `CSG_SOLID` in their place. The writer rebuilds the primitive in the part's frame and
  compares the whole body with `Brep::same_content`. An edit, even a move, can make the
  construction stale. Different numbering or seams can also fail the check. If the check
  fails or other records need the boundary, the writer keeps the faces and reports
  `Omitted::Primitive`. Ask for it only where the reader is known to take such solids: another
  program can leave the body out and not say so, as Open CASCADE 7.8.1 and 8.0.1 do.
- For a planar extrusion or revolution, ask for
  `WriteOptions::with_sweep(part, body, Sweep { source, exchange, context })`.
  Use the `SourceSolid` from the built body, an `Arc<Exchange>` shared by all requests from
  its file and the matching `ImportedBody::context`. The profile and trims refer to that
  file. The writer resolves them in their own units and writes one `EXTRUDED_FACE_SOLID`
  or `REVOLVED_FACE_SOLID` in the output's length unit and radians, even for an input given as an area.
  Ask only for readers that support those entities. The same boundary check applies here, but for
  the rounding of a profile that lies in a plane turned against the part's axes: the topology is the
  same, and each point that fixes a curve or a surface (the ends of a line, the corners of the square
  about a circle, the poles of a spline) is no farther off than the last digits of the written
  numbers can move it, never by more than the resolution. Between these points the body is off by no
  more than they are. Where the rebuilt body differs by more or has other
  edges or knots, or the profile cannot be verified, the ordinary body goes out and
  `Omitted::Sweep` gives the reason. No sweep is requested by default.
- For a body made by a tree with operations, or a copy, ask for
  `WriteOptions::with_tree(part, body, Tree { source, exchange, context })` with the same three
  values as for a sweep. The operations go out as one `CSG_SOLID` whose tree has a `BOOLEAN_RESULT`
  for each, a copy as a `SOLID_REPLICA`. A node several operations use is written once. The writer
  does all operations again and applies the same boundary check, to the bit also where a profile in it
  is turned, within the limits of the read and the budget of the body. A tree with a solid given by its faces or a swept disc in it, and the copy
  of a copy, keep their faces: `Omitted::Tree` names the entity. The last request made for a body
  replaces the others.
- A face that winds round its surface for more than a whole turn, such as the cylinder of a thread, is
  written in pieces of at most half a turn, and the edges its cuts cross in parts. The body in memory
  is not changed. A reader finds the pieces as faces of their own, and this crate's reader keeps them
  so: the volume is the same, the number of faces is not. More than a turn is by more than the file's
  uncertainty, so a face of just one turn is written whole, but not on a ball: its file has no seam,
  and a face that takes up the whole turn leaves a reader no place for one. `Written::uncut` lists
  such a face that was written whole, and why: a record kept from a file that was read is on it, for
  one, which can name one item only. A mesh of a face in pieces is linked to the surface they are on,
  as the link takes one item: it no longer says which part of the surface. An edge that a mesh is linked to is written whole, and so
  is a face whose cuts would cross it. No `PCURVE` is written.
- Assemblies: each part is built once, and the product tree places it. Parts in external files are
  joined from text the caller has read.
- Part 21 references. Give `external::points::Delivery::new` the root key and a map of
  parsed exchanges. Use `bind_points` for Cartesian points alone, `bind_points_and_directions`
  when the delivery can also supply directions, or `bind_placements` when it can also supply an
  `AXIS2_PLACEMENT_3D` or an `AXIS1_PLACEMENT`, which come with the point and the directions they
  name in their own file. Each takes a budget and a stop. Keep the
  findings and pass the working exchange to `read` or `import`, which checks each use.
  Points take their units from the representation using them. Direction ratios have no units.
  A supplying file that states another length unit is read the same way and named in `other_units`.
  The application chooses and limits the files. `write::Written::into_point_files` splits
  out only the points, in memory.
- Tessellated shapes, kept as meshes beside the bodies.
- AP242 scan points with optional normals, RGB colours and intensities. A scan stays in
  the part's frame, however often the part is placed. It contributes no body or volume.
- Named sets of free curves. In AP242 editions 2 and 3, each use has its own trim and
  direction. Two uses can share a line. Removing one leaves any gap open and keeps the
  other use intact. A set expresses neither path connectivity nor a length constraint.
  A construction axis along the line belongs to `Part::construction`. It shares the
  line's origin and direction and has no end points or edges of its own.
- Colours, layers, materials, persistent identifiers, geometric validation properties, and semantic
  PMI (dimensions, tolerances and datums). A modifier may be a plain enumeration word.
  If the file supplies a type, the reader checks it against the attribute. For example,
  `MAXIMUM_MATERIAL_REQUIREMENT` can occur on both a tolerance and a datum reference.
  Swapping their types leaves the affected modifier out and reports the word and supplied
  type in `pmi::Loss::ModifierType` on the tolerance, with the datum letters where applicable.
  One exception, for compatibility: on a datum, `DATUM_REFERENCE_MODIFIER(.X.)` is still read,
  though it names the select and not the type chosen. The writer gives
  `SIMPLE_DATUM_REFERENCE_MODIFIER(.X.)`.
- What no reader takes: named in the report, and given on request as records that a caller can keep,
  each group of them tied to the parts, faces and PMI it is about.
- The accuracy a file states may close gaps. It takes no side out of a polygon: a `POLY_LOOP` side
  from the resolution (1e-5 mm) up is an edge, and the two ends of a thinner one are one corner in
  every face, with `Note::EdgeCollapsed`. A face with no area left goes with `Note::SliverDropped`.
  For an `EDGE_CURVE` it is the same. A plate, fin or slit thinner than that is refused
  (`BuildError::Folded`, with its two faces; `BuildError::Degenerate` for polygons).
- A spline surface whose ends lie within the stated accuracy of each other is closed there, both
  ways for a ring, and `Note::Recognized` says how far it moved.
- Optional steps on import: closing gaps, healing, and building a refused solid as surfaces. A
  face that cannot be read then costs itself alone: the others come in as a sheet, and
  `Built::surfaces` lists each one left out with its cause.

## Main entry points

- `import`: builds everything in an `Exchange`, and returns `Import` with an `ImportReport`.
- `read`, then `build`: the same in two steps.
- `ReadOptions`: units to assume, gaps to close, healing and proof accuracy.
- `ProductTree`: the assembly as placed instances.
- `ListedMesh::scanners` and `ImportedMesh::scanners`: the devices a `SCAN_3D_MODEL`
  names in its `scanner_info` set. Each `SCANNER_BASIC_PROPERTIES` record gives the
  device identification and its frame at acquisition. The origin and optional
  uncertainty are in millimetres. To place the samples, apply only the transform from
  `ProductTree::placements_of_mesh`. A property that cannot be read or belongs to
  no single scan stays in the unused records under its own entity id. The points
  can still be read.
- `write::write_bodies` and `write::write`: bodies, or a tree of parts, to a file.
  `write::write_files` splits an assembly over several files.
- `pmi`, `material`, `presentation`, `ids`, `validation`, `tessellated`, `external`: the modules for
  the other data.
- `nets::read`: the records that the import does not use. `Nets::to_text` saves them, and
  `write::KeptNets` hands them to a write.
- `StepError`, `BuildError`.

A file that names no length or angle unit is refused unless the caller says what to assume. A body
that cannot be built is reported with its cause, and the rest of the file is still built.

## Saving which body or face was picked

`ImportedBody::number` and `Built::face_numbers()` number the bodies of a file and
the faces of each body by the file's own lists (`Numbering::File`). The same STEP
text, read with the same options and numbering rule, gives in every later version
the same body numbers, and each face the number of its place in the file.

- **Bodies:** the solids and surface models in the order in which the
  representations, by id, first list them. A surface model has one number for each
  shell it lists, because its shells may be read as one body or as several.
- **Faces:** the shells of the solid or model in their order, the faces of each in
  its order. A face listed again is counted again.
- A body or face left out keeps its number unused. Faces made one have the lowest
  of their numbers.
- The pieces of a split face, and walls the reader adds, come after the file's
  faces. A piece's number depends on its own face alone, but another version may
  cut that face otherwise.

Not covered: the faces of a solid given by its construction (`BLOCK`, a swept
solid, a tree), and the bodies of a file whose topology no representation lists.

The numbers hold for the same file text. In a file that was changed even a listed
place can be another face, and a number another body: compare the shape there.

To save a pick and find it again:

1. Save `Numbering::code()` of the rule, the body's `source.numbers()` (all of them), and
   `Built::saved_face(face)`: the face's number and how many faces the file listed.
   Keep them together: under another rule the same number can be another face.
   Where a part is placed more than once, save the `Occurrence` too
   (`Imported::placements(number)`): the way to that placement through the assembly.
2. Ask `Numbering::from_code(code)` for the rule. `None` is a code this version does
   not know: refuse the saved numbers there, before anything is read, and don't use
   another rule. With `Some(rule)`, read the same text under
   `ReadOptions::numbering_by(rule)`.
3. Ask `Imported::holding(numbers)` for the body, and compare the whole list. It is
   the saved one if one body comes back and its `source.numbers()` are all the saved
   ones and no others. Otherwise the model's shells are now put together in another
   way, or the body is not read. `Imported::numbered(n)` is not enough: it looks at
   the first number of each body only.
4. Ask `Built::find_face(saved)` for the face. `Became::Face` is one face, the one
   saved. `Split`, `Joined` and `LeftOut` say that it is no longer one face of its
   own: tell the user, and don't take a neighbour. `healed` says that the
   import-time heal changed it. `NotComparable` says that the file was changed and
   lists another count of faces.

`Built::source_faces()` gives the same answer for every face the file lists.

Numbers saved from 0.8.0 are read with `Numbering::V0_8`, which counts what was read.
Steps 1 to 3 are the same, but that rule has no report: `find_face` gives `None` and
`source_faces` is empty. Ask `Built::face_of_0_8(number)` for the face.
`OldFace::Face` is the one saved. `OldFace::Unresolved` says that 0.8.0 had, or may have
had, a face with that number and why none is known to be it, and `OldFace::None` that
there never was one: let the user pick again. Never look the number up under
`Numbering::File` then: there the same number can be another face.

This needs a number that 0.8.0 gave, the same file text, and the import settings the
number was saved with: the options but for the numbering, the document's resolution, and
how the operation proves and how much work it may do. The lookup can't see whether they
are the same.

0.8.0 refused some bodies that are read now, and gave them as a sheet of some of their
faces where the caller asked for that: one with a wide gap, with a cone placed from past
its apex, with a `FACE` of polygons beside other faces, with a face on a scaled
`SURFACE_REPLICA`, with an edge over the gap of a rim that is not quite closed, with a
`POLY_LOOP` side no longer than the accuracy the file states, with a wall of no width along
a closed spline, or on a spline ring whose ends don't quite meet. A void outside its solid was kept: the numbers of its
faces name none now. A surface model whose closed shells touch was one body. To find which
faces the sheet had, such a body or model is built again by the reader's rules of 0.8.0,
and so is each body that is surfaces now. So is a body with a face whose surface 0.8.0 read
as another kind, or whose small rim it took for a point, within the accuracy the file states:
another face of it may have been gone for that. The surface is read twice to see it. That is
under this rule only: the second reading of all surfaces has once the work allowed for one
build, and so has each of up to two more builds and the search for the faces. All of it is in
the work counted for the body. The body you get is the same as
without it. The rules are the reader's: what a change in the kernel below does to a face
is not seen.

The shells of a model that touch are a body each now. The first one has the model's
number. The faces of all of them have the numbers they had in the model, and
`ImportWarning::ClosedShellsApart` names it.

## Choosing the length unit of a file

A file is in millimetres unless told otherwise. `WriteOptions::in_unit` takes another `LengthUnit`:
centimetre, metre, inch or foot.

```rust
let options = WriteOptions::default().in_unit(LengthUnit::Inch);
```

Everything you hand over stays in millimetres, and so does everything `Written` says. In the file
all lengths, areas and volumes are in the unit: geometry, placements, meshes, scans, PMI,
validation figures and the stated accuracy. A file read back gives millimetres again, off by no
more than the rounding of the last digit.

Two things keep a unit of their own, which the file states beside them:

- a dimension with a number format stays in the unit it is shown in, since two decimals of a
  millimetre are not two decimals of an inch;
- an attribute that is a plain number with a unit for a name stays as it is.

Limits so close that they would be one number in the unit are left out and listed.

## Writing instructions for a region of a ply

`write::write_composite` writes the instructions of a laminate for a region of a ply, which need AP242
edition 4: areas such as a no-splice area, lines such as a guide curve, and points such as a
strategy point (`InstructionKind` has them all). Give the ply's shape a `PlyShape::key` of your own
and name it in `Instruction::target`: the instruction stays with that ply however the plies are
ordered, and is never given to another that looks the same. An area has an outline and a frame, a line
a curve and a point its point, all in the part's coordinates, in millimetres; that is this
writer's convention, as the recommended practice names none of them. The frame does not move the
others. An instruction without its ply or what locates it is left out and listed with its cause, or
refuses the file where the options ask for that. `Instruction::document` states the id, name and
version of the document that specifies it.

`composite::read` returns the instructions of a file with their plies. `Instruction::located` tells a
location that the file doesn't give from one that leads nowhere, and `Instruction::documents` has the
documents the file names; none is opened. Butt and overlap splices, which also state a gap or an
overlap, and what a user defines are not read: `Composites::unread` names each.

## Writing a scan

Give `write::Scan::new` the name, part index and local points in millimetres. Set
`normals`, `colours` or `intensities` to `Some` with one entry per point, in point order.
Leave an absent channel at `None`. A zero reading, a black sample and a zero direction
are all supplied values. Nonzero direction ratios give unit normals on read. A short
or long list, a non-finite direction ratio or a non-finite intensity refuses the write
with the scan index and the affected channel.

Set `scan.scanner` to `Some(write::Scanner::new(name, identification, location))`
to record the device. Its frame is local to the scan. The origin and optional
positive `uncertainty` are in millimetres. Only the part placement moves the points.
`Written::scans` gives the id of the `SCAN_3D_MODEL` that links the device to its
dataset. Without a device it gives the dataset id directly.

For a scan that several devices took, put the others in `more_scanners`. For one of
several clouds, put the others in `more_clouds`, each a `write::Cloud` with its own
name, points and channels. Both lists are written in their order into one
`SCAN_3D_MODEL`. Several clouds need at least one device, since the schema wants one,
and are refused without. A fault in one of the other clouds names it by its index.

`WriteOptions::with_scans` takes the scans and a total limit. Three points with all
three channels cost twelve entries, even if the part occurs twice. All clouds of a
scan and all files of a split export share the limit. The reader's separate ceiling on
points still applies.
AP242 editions 2 to 4 hold any combination of these channels in one dataset. Edition
1 leaves out the entire scan and reports it, or refuses the write in strict mode or
if no geometry would remain.

When writing a scan, the writer checks for cancellation while building
its lists, while validating the dataset and again while producing the
file text. During formatting it checks before each instance and after
every 4,096 entries of a list, including on a second pass for dense
data. A cancelled export returns `WriteError::Cancelled` without a
partial file.

## Cubic Bézier triangles in AP242

`write::write_cubic_face` writes one standalone face in editions 2, 3 or 4.
Give it the points in millimetres and a row of ten zero-based point indices
for each patch. In each row the poles run around the boundary in barycentric
order 300, 210, 120, 030, 021, 012, 003, 102, 201, then 111 at the centre.
Two neighbours can share four point indices in opposite order on one edge.

The [EXPRESS declaration](https://github.com/expresslang/smrlv11/blob/235d9ef42ed644f18d4da9b57d49139afcca23b3/schemas/resources/geometric_model_schema/geometric_model_schema.exp#L1962-L2000)
requires ten slots and empty normals. It leaves the slot order open.
Supply a checked `tessellated::CubicOrder` giving the file slot of each pole.
The writer makes indices one-based and returns the file and face number.
To facet the result, pass that number, the same order, a scale of 1 mm per
unit and a distance limit to `tessellated::cubic_mesh`. Its deviation bound
applies to the approximation. The file keeps the original control net.

Edition 1 and out-of-range indices refuse the write. So do patches that can't
be faceted together: a side drawn together to a point, two sides through the
same points in the same direction, and patches that meet along two sides.
The last, a pillow of two patches, can be a sound surface: it is our own
triangulation that cannot keep its corners apart. These three are all that is
looked for. Patches that cross, overlap in part or touch at a point are not,
and no fineness of the triangles is promised to work. The ordinary import
still reports an unsupported face because it cannot infer a producer's
order. No exact or hybrid solid is built.

## Datum precedence after an assembly edit

Read a position tolerance's `Tolerance::datums` in order, primary first. Each entry is one
compartment. Several references in a single compartment form a common datum. The order of
the part's datum features and their Part 21 entity numbers do not give their precedence.

The [shared plate tests](tests/write/shared_plate.rs) place one plate at 20 and 80 mm.
They carry the imported PMI onto the plate with `pmi::on_bodies`, move the second use to
85 mm and read the new AP242 edition 3 file. The same 8 mm bore has a different position
requirement under A | B | C and A | C | B. Reversing the records or renumbering their
references leaves the requirement unchanged.

To check face color as well, give only the bore of the second use a color. Read the
export into a fresh model, first as written and then with the records reordered and
renumbered. The position requirement must still refer to the bore in the same datum
order. The first use and the other faces of the second use must remain uncolored.

## Carrying exact links on an AP242 mesh

Use `write::Mesh::of_import_for_edition` with the original exchange and the intended
output edition. Give `WriteOptions::in_edition` the same edition. The older
`Mesh::of_import` leaves out the links. `Mesh::of_import_with_links` continues to
take a caller's face map within one edition.

1. For a wire or a geometric set the ordinary import reads its linear edges. To
   read the edges on shells and solids too, set `ReadOptions::tessellated_edges`
   to `tessellated::MeshEdges::IncludeBoundaries`. Otherwise the checked conversion
   reports their skipped links. For a staged read, pass the same options to
   `read` and `tessellated::read_with_options`. The usual point and corner limits apply.
2. Build one `write::MeshLinks` for the output part. Use `add_body` for the whole
   solid or shell, `add_face` and `add_edge` for topology. For an unchanged body,
   `Built::faces` and `Built::edges` pair input numbers with body IDs. After a
   split give only the chosen successor. For a bare plane or line use `add_plane`
   or `add_line` with the owner of the exact output geometry. The writer checks
   its kind and uses its newly allocated number. If the body writes one edge
   for several sectors, the writer refuses the ambiguous link.
3. Check `Mesh::unresolved_links()`. Each entry gives the input item, target and
   cause. An absent optional link stays absent without an entry. Planning and
   writing list each loss in `Omitted::UnresolvedMeshLink`. Strict export refuses
   the first. Repair the map and convert again before retrying.

In editions 1 and 2 a plain face or edge can name an exact successor in the
map. Editions 3 and 4 require a face with a surface or an edge with a curve.
A plain target there is invalid even on downgrade. The caller establishes the
correspondence. Checking the selection does not prove that the shapes coincide.
Geometry links other than planes and lines, a wire's outer link, point sets and
curved tessellation are outside this conversion. The [edition tests](tests/write/mesh_links.rs)
give the four schema sources and exercise the written entity references.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-p21](../scx-p21/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-ssi](../scx-ssi/README.md), [scx-brep](../scx-brep/README.md),
  [scx-mass](../scx-mass/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-planar](../scx-planar/README.md),
  [scx-make](../scx-make/README.md), [scx-repair](../scx-repair/README.md) and
  [scx-mesh](../scx-mesh/README.md).
- Used by [scx-iges](../scx-iges/README.md), [scx-cadir](../scx-cadir/README.md),
  [scx-rig](../scx-rig/README.md) and [scx-fuzz](../scx-fuzz/README.md).

## More

- [Public items](../../docs/api/scx-step.md). This page is generated and may lag behind the source.
