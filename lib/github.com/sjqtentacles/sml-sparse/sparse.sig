(* sparse.sig — CSR/COO sparse matrices. *)

signature SPARSE =
sig
  type coo = { rows : int, cols : int, entries : (int * int * real) list }
  type csr = { rows : int, cols : int, vals : real array, colIdx : int array, rowPtr : int array }

  (* Dimension / shape error. *)
  exception Dim of string

  (* --- construction / conversion --- *)

  (* Build CSR from COO triples. Duplicate (row,col) entries are SUMMED.
     Raises Dim for a negative dimension or an entry outside rows x cols. *)
  val fromCoo   : coo -> csr
  val toCoo     : csr -> coo
  val fromDense : real list list -> csr
  val toDense   : csr -> real list list
  val eye       : int -> csr          (* n x n identity *)
  val identity  : int -> csr          (* alias for eye *)
  val diag      : real list -> csr    (* square matrix with the given diagonal *)

  (* --- queries --- *)

  val dims   : csr -> int * int       (* (rows, cols) *)
  val nnz    : csr -> int             (* number of stored entries *)
  val get    : csr -> int * int -> real
  val getRow : csr -> int -> real list

  (* --- transforms --- *)

  val transpose : csr -> csr
  val scale     : real -> csr -> csr
  val map       : (real -> real) -> csr -> csr   (* applies to stored values *)

  (* Elementwise add / subtract; operands must share dimensions, else Dim. *)
  val add : csr * csr -> csr
  val sub : csr * csr -> csr

  (* --- products --- *)

  (* sparse matrix * dense vector *)
  val spmv     : csr -> real list -> real list
  (* sparse * sparse -> sparse (inner dims must match) *)
  val spmm     : csr * csr -> csr
  (* sparse * dense (dense given as rows) -> dense rows *)
  val mulDense : csr -> real list list -> real list list

  (* Test oracle: returns (spmv result, equivalent dense mat-vec result). *)
  val denseParity : csr -> real list -> real list * real list
end
