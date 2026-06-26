# sml-sparse

[![CI](https://github.com/sjqtentacles/sml-sparse/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-sparse/actions/workflows/ci.yml)

Sparse matrix library for Standard ML. Provides two standard formats — **COO**
(coordinate list) and **CSR** (compressed sparse row) — with conversions,
element access, transpose, scaling/map, elementwise add/subtract,
sparse·vector (`spmv`), sparse·sparse (`spmm`), and sparse·dense (`mulDense`)
products. Dimension mismatches raise `Sparse.Dim`.

## Formats

- **COO** (`coo`): easy to construct; list of `(row, col, value)` triples.
- **CSR** (`csr`): efficient for row access, `spmv`, and algorithms like CG.
  Three arrays: `vals`, `colIdx`, `rowPtr` (standard CSR layout).

`fromCoo` **sums** duplicate `(row,col)` entries and drops explicit zeros, so the
stored representation is always canonical.

## API

```sml
exception Dim of string

(* construction / conversion *)
val fromCoo   : coo -> csr           (* duplicates summed *)
val toCoo     : csr -> coo
val fromDense : real list list -> csr
val toDense   : csr -> real list list
val eye       : int -> csr
val identity  : int -> csr
val diag      : real list -> csr

(* queries *)
val dims   : csr -> int * int
val nnz    : csr -> int
val get    : csr -> int * int -> real
val getRow : csr -> int -> real list

(* transforms *)
val transpose : csr -> csr
val scale     : real -> csr -> csr
val map       : (real -> real) -> csr -> csr
val add       : csr * csr -> csr
val sub       : csr * csr -> csr

(* products *)
val spmv     : csr -> real list -> real list
val spmm     : csr * csr -> csr
val mulDense : csr -> real list list -> real list list

val denseParity : csr -> real list -> real list * real list  (* test oracle *)
```

## Examples

```sml
val a = Sparse.fromDense [[1.0,2.0],[0.0,3.0],[4.0,0.0]]   (* 3x2 *)
val b = Sparse.fromDense [[1.0,0.0,2.0,0.0],[0.0,5.0,1.0,1.0]]  (* 2x4 *)

val c   = Sparse.spmm (a, b)              (* 3x4 sparse product *)
val ax  = Sparse.spmv a [1.0, 1.0]        (* sparse * vector *)
val n   = Sparse.nnz a                    (* 4 stored entries *)
val v   = Sparse.get a (2, 0)             (* 4.0 *)
val aI  = Sparse.spmm (a, Sparse.eye 2)   (* = a *)
```

## Known limitations

- `denseParity` is a **testing helper** that reconstructs a dense matrix (via the
  bundled `sml-matrix`) for comparison — not suitable for large matrices.
- `spmm`/`mulDense`/`add`/`sub` go through COO internally; they are correct and
  validated but not optimized for very large matrices.
- No block-sparse, CSC, or symmetric storage formats.
- `get`/`getRow` do bounds checking and raise `Dim`; arithmetic ops raise `Dim`
  on shape/inner-dimension mismatch.

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-sparse
smlpkg sync
```

Reference from your `.mlb`:

```
lib/github.com/sjqtentacles/sml-sparse/sparse.mlb
```

## Building and testing

```sh
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make clean
```

## Project layout

```
sml.pkg
Makefile
lib/github.com/sjqtentacles/sml-sparse/
  sparse.sig     SPARSE signature
  sparse.sml     COO/CSR + get/transpose/scale/map/add/sub/spmv/spmm/mulDense
  sparse.mlb
test/
  test.sml       round-trips, dup-summing, products vs sml-matrix oracle, Dim raises
```

## License

MIT. See [LICENSE](LICENSE).
