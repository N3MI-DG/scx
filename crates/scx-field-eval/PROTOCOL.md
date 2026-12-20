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
serves it until stdin closes. Restart to change the graph. The worker does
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
4 resource limit and 5 missing binding. Reject the entire batch on failure.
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
