# sml-sparse

[![CI](https://github.com/sjqtentacles/sml-sparse/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-sparse/actions/workflows/ci.yml)

Sparse matrix representations for Standard ML. Provides two standard formats —
**COO** (coordinate list) and **CSR** (compressed sparse row) — with conversion,
transposition, and sparse matrix–vector multiplication.

## Formats

- **COO** (`coo`): easy to construct; list of `(row, col, value)` triples.
- **CSR** (`csr`): efficient for row-access, `spmv`, and algorithms such as CG.
  Uses three arrays: `vals`, `colIdx`, `rowPtr` (standard CSR layout).

## API sketch

```sml
(* Build a 3×3 identity matrix as COO, convert to CSR *)
val coo : Sparse.coo = {
  rows = 3, cols = 3,
  entries = [(0,0,1.0), (1,1,1.0), (2,2,1.0)]
}
val csr = Sparse.fromCoo coo

(* Sparse matrix-vector multiply: A * [1,2,3] *)
val result = Sparse.spmv csr [1.0, 2.0, 3.0]   (* [1.0, 2.0, 3.0] *)

(* Round-trip *)
val coo' = Sparse.toCoo csr
val csrT = Sparse.transpose csr

(* Parity check vs dense reference *)
val (sparse_result, dense_result) = Sparse.denseParity csr [1.0, 2.0, 3.0]
```

## Known limitations

- No in-place mutation; all operations return new structures.
- `denseParity` is a testing helper that reconstructs a dense matrix for
  comparison — not suitable for large matrices.
- No block-sparse or symmetric storage formats.
- Index validation is not performed; malformed CSR (e.g. out-of-range `colIdx`)
  causes silent incorrect results or array bounds exceptions.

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
  sparse.sml     COO/CSR implementation + spmv + transpose
  sparse.mlb
test/
  test.sml       round-trip, spmv, transpose tests
```

## License

MIT. See [LICENSE](LICENSE).
