# Local batch query example

Build once and run the standard-library Python driver from the SCX workspace.

```sh
cargo build --locked -p scx-field-eval --example query
python3 crates/scx-field-eval/examples/query.py target/debug/examples/query
```

The driver writes the SCXF v2 graph for `1 / x`, starts a single Rust worker
and checks five requests, including recovery after a division by zero. The
worker accepts v1 and v2 [SCXF files](../scx-field/README.md). Start it with
`query GRAPH.scxf`. It reads and validates one graph, compiles one tape and
serves it until stdin closes. Restart to change the graph topology. The optional parameter mode below changes constants in place. The worker does
not load user code or bind external geometry.

## Binary framing, example version 1

Use binary pipes, one request followed by one response, all fields little
endian. This framing is independent of the graph version.

| Stream | Layout |
| --- | --- |
| Request | u32 point count N (0 through 65,536), then N triples of IEEE binary64 X, Y, Z in mm |
| Success | u32 zero, then N binary64 field values in input order |
| Failure | One nonzero u32 status with no samples |

Status 1 means invalid input, 2 unsupported operation, 3 unknown result,
4 resource limit, 5 missing binding, 6 cancelled, 7 kernel defect and 8 refused. Reject the entire batch on failure.
The next request can still be sent. Read exactly the stated payload lengths
since pipe reads can be partial. JavaScript clients can use little-endian
`DataView` methods and should keep SCXF asset IDs and revisions as BigInt.

Clean EOF between requests ends the worker. An invalid graph, truncated
request, oversized count or I/O failure terminates it with a nonzero exit
and a diagnostic on stderr. Treat any incomplete response as an error.
The example assumes a trusted local caller. Bound execution time and memory
externally before accepting arbitrary workloads.

Samples estimate field values. Arithmetic graphs can express dimensionless
or non-distance quantities. Never use these estimates alone to certify
clearance or topology.

## Reusing a parameterized plan

Start `query GRAPH.scxf ID ...` to select distinct reachable scalar
constants by node ID. Insert one little-endian binary64 per ID immediately
after the count in **every** request. Their order follows the command
line. The complete parameter vector is mandatory even for zero points.
Failure leaves the stream aligned. A non-finite parameter is rejected
before updating the plan. A domain error during evaluation can occur after
the update. Supply the next full vector regardless. Changing topology or
the ID list requires a fresh process.

Run from the workspace root with a new output path.

```sh
cargo build --release --locked -p scx-field-eval --example query --example wing
target/release/examples/wing target/param-wing.scxf
python3 -B crates/scx-field-eval/examples/sweep.py target/release/examples/query target/param-wing.scxf
```

The script uses the example's setback, taper and twist IDs, including
the stored taper convention of tip chord minus root chord. It sends an
invalid parameter first, then 1,001 designs with 256 points each and
checks every result against an independent Python formula. It requires
Python 3.10 or later. This measures point queries including Python packing,
pipe round trip and decoding. It excludes the independent checks, mesh
extraction and fluid simulation.
