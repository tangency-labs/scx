# A STEP motor in an implicit saddle

Run from `prototypes/motor-demo` using the repository Rust toolchain. The standalone
manifest depends on the SCX crates by path. It does not change SCX layering.

```sh
./run.sh
cargo test --locked
```

The script fetches the pinned motor with curl and verifies SHA-256 before use. Open
`target/motor.html` in a WebGL 2 browser. Drag, zoom, pick either component, or
hide one to inspect the other. Run `./run.sh 0.5` to widen the clearance to 0.5 mm.
Each run replaces the generated previews and graphs under `target/`.

The part frame is the shared coordinate system, in mm. We import the single STEP
solid in its **own frame**, without applying its assembly placement. The cylindrical
case spans Y = −12.7 to 7.3. Its largest cylindrical face provides the radius.
The saddle spans Y = −5.7 to 0.3. Two 1.7 mm through holes on 14 mm centres run along Z. These measurements
apply only to the pinned fixture. Reusing the example for another motor requires
new bindings and a new contract.

The native shaft, saddle and 45 interface checks share one work budget and
cancellation token across point and box queries. The imported body refuses
unmetered queries. The demo also verifies that a budget covering only the
external load cannot pay for the native search and that a pre-cancelled query
spends no work.
The reported total excludes import, display tessellation and preview meshing.

## Two query paths

The direct path registers the imported B-rep as an external field and subtracts
the motor offset by the requested clearance from the drilled stock. It reopens
`target/native-saddle.field` with the original STEP binding (entity 26, revision 1).
The host must supply the pinned STEP snapshot and the two bore references.
The graph stores the offset and revision, so it can be queried without replaying
the authoring operations. Point checks cover both sides of the 1 mm diameter shaft and the clearance surface,
the stock exterior and a through hole. Box queries enclose the sampled crossing
and check a retained region below the motor. Replacing the STEP binding with
revision 2 must reject old point and box queries. A rebuilt graph uses the new
revision and a 0.1 mm larger clearance.

The faster display path cuts the analytic cylinder envelope around the case.
SCX serializes this graph to `target/saddle.field`, reads it back and resolves
the three revisioned references. Changing the radius invalidates the old reference.
Separately, 45 points on the analytic saddle are compared with native STEP signed
distances within 0.0000001 mm. This threshold checks numerical agreement at those
points. It provides no coverage between samples. A failed or ambiguous sample
prevents success. SCX tessellates the B-rep and meshes the field independently.
The HTML contains only derived display buffers. Even zero unresolved cells does
not certify the mesh, the clearance or a watertight union.

## Interspace fixture

The independent Interspace draft accepts the default 0.25 mm candidate.
Candidate revision `r2` binds the `SCFG` header. The graph payload and
contract revision `r1` are unchanged.
Run the following from this directory after `./run.sh` with no argument.
Set `INTERSPACE` to the path to the independently installed reference project.

```sh
python3 "$INTERSPACE/interspace.py" contract.json evidence.json target/saddle.field
```

The default verdict is indeterminate until the evidence is independently trusted.
For this inspectable fixture, append `--trusted` to simulate that trust decision.
Changing the graph invalidates the digest even under that flag.

Method `saddle-v1` concerns the analytic graph with the following fixed bindings
only. The first external key and revision are the binary64 bits of 0.25 and 4.25,
respectively, denoting a Z cylinder of half-length 10 and radius 4.25 offset by
0.25, centred at the origin before the rigid transform. Keys 100 and 101,
revision 1, are Z cylinders at (±7, −2.7, −3.25) in left-to-right order, radius
0.85 and half-length 5. Verify all bindings independently of the graph digest.

- Subtraction creates full bottom circular rims at Z = −6.5. The nearest rim
  point to the case axis is 6.15 mm away, beyond the 4.5 mm bore. No rim
  intersects a stock edge. Profile errors are at most 0.000001 mm.
- The stock fits inside the permitted box with 0.1 mm margin and the ends
  survive subtraction. A 0.000001 mm allowance covers binary64 parameter
  conversion here and above (each absolute conversion error is below 1e−14).
- The excluded box fits within the cylindrical case. Inside the saddle span
  its farthest corner radius is √18 mm. The minimum gap is 4.5 − √18 mm,
  attained on either lower diagonal, between 0.257 and 0.258 mm. This box
  covers only a core region. The independent native samples address the
  curved case itself.

## Provenance

[Motor-CC-3.3V-WlToy911.step](https://github.com/FreeCAD/FreeCAD-library/blob/abe9eaf5243196137c68b25dda740b30dae6a423/Electrical%20Parts/Motors/DC%20motor/Motors/Motor-CC-3.3V-WlToy911.step)
by Almisuifre (STEP header), via FreeCAD-library, [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).
The source is downloaded unchanged. The display tessellation is derived and recoloured.
