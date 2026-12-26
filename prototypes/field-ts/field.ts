// Written for solidcorex. SCXF prototype authoring, no geometry evaluation.
export type Point = readonly [number, number, number];
export type Rotation = readonly [Point, Point, Point];
export type Expr = Readonly<{id: number}>;
export type Unary = "neg" | "abs" | "sqrt" | "sin" | "cos";
export type Binary = "add" | "sub" | "mul" | "div" | "union" | "intersection" | "difference";
const tags = {
  union: 3, intersection: 4, difference: 5, add: 12, sub: 13, mul: 14, div: 15,
  neg: 16, abs: 17, sqrt: 18, sin: 19, cos: 20,
} as const;

function triple(p: Point): Point {
  if (p.length !== 3 || !p.every(Number.isFinite)) throw new RangeError("invalid XYZ");
  return p;
}

/** Each handle belongs to exactly one append-only graph. */
export class FieldGraph {
  #records: Uint8Array[] = [];
  #refs = new WeakSet<Expr>();
  #version = 1;

  #id(e: Expr): number {
    if (!this.#refs.has(e)) throw new TypeError("node belongs to another graph");
    return e.id;
  }

  #emit(tag: number, children: Expr[] = [], values: number[] = [], keys: bigint[] = []): Expr {
    if (this.#records.length >= 65536) throw new RangeError("SCXF graph full");
    if (!Number.isInteger(tag) || tag < 1 || tag > 20) throw new RangeError("invalid operation");
    const record = new Uint8Array(1 + 4 * children.length + 8 * (values.length + keys.length));
    record[0] = tag;
    const view = new DataView(record.buffer);
    let offset = 1;
    for (const child of children) {
      view.setUint32(offset, this.#id(child), true);
      offset += 4;
    }
    for (const value of values) {
      if (!Number.isFinite(value)) throw new RangeError("nonfinite parameter");
      view.setFloat64(offset, value, true);
      offset += 8;
    }
    for (const key of keys) {
      if (BigInt.asUintN(64, key) !== key) throw new RangeError("invalid unsigned 64-bit key");
      view.setBigUint64(offset, key, true);
      offset += 8;
    }
    const handle = Object.freeze({id: this.#records.length});
    if (tag > 7) this.#version = 2;
    this.#refs.add(handle);
    this.#records.push(record);
    return handle;
  }

  sphere(center: Point, radius: number) {
    if (!(radius > 0)) throw new RangeError("invalid radius");
    return this.#emit(1, [], [...triple(center), radius]);
  }
  box(center: Point, half: Point) {
    if (half.some(x => x <= 0)) throw new RangeError("invalid half extent");
    return this.#emit(2, [], [...triple(center), ...triple(half)]);
  }
  rigid(child: Expr, rows: Rotation, translation: Point) {
    if (rows.length !== 3) throw new RangeError("expected three rows");
    // The SCX reader checks proper axes with its own frame tolerance.
    return this.#emit(6, [child], [...rows.flatMap(triple), ...triple(translation)]);
  }
  external(id: bigint, revision: bigint) { return this.#emit(7, [], [], [id, revision]); }
  xyz(): [Expr, Expr, Expr] { return [this.#emit(8), this.#emit(9), this.#emit(10)]; }
  constant(value: number) { return this.#emit(11, [], [value]); }
  unary(op: Unary, child: Expr) {
    if (!(tags[op] >= 16)) throw new TypeError("invalid unary operation");
    return this.#emit(tags[op], [child]);
  }
  binary(op: Binary, a: Expr, b: Expr) {
    if (!(tags[op] < 16)) throw new TypeError("invalid binary operation");
    return this.#emit(tags[op], [a,b]);
  }

  encode(root: Expr): Uint8Array {
    const id = this.#id(root);
    const bytes = new Uint8Array(this.#records.reduce((n, r) => n + r.length, 13));
    bytes.set([83, 67, 70, 71, this.#version]); // SCFG, version
    const view = new DataView(bytes.buffer);
    view.setUint32(5, this.#records.length, true);
    view.setUint32(9, id, true);
    let offset = 13;
    for (const r of this.#records) {
      bytes.set(r, offset);
      offset += r.length;
    }
    return bytes;
  }
}
