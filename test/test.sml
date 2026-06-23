structure Tests =
struct
  open Harness
  structure S = Sparse
  fun approx xs ys = List.length xs = List.length ys andalso
    List.all (fn (a,b) => Real.abs (a - b) <= 1E~9) (ListPair.zip (xs, ys))
  fun run () =
  let
    val coo = { rows = 2, cols = 3, entries = [(0,0,1.0),(0,2,2.0),(1,1,3.0)] }
    val csr = S.fromCoo coo
    val () = section "CSR round-trip"
    val () = checkInt "entry count" (3, List.length (#entries (S.toCoo csr)))
    val () = section "spmv parity"
    val x = [1.0, 2.0, 3.0]
    val (sparse, dense) = S.denseParity csr x
    val () = check "matches dense mat-vec" (approx sparse dense)
    val () = section "transpose"
    val t = S.transpose csr
    val () = checkInt "transpose rows" (3, #rows t)
  in Harness.run () end
end
