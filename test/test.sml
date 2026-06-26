structure Tests =
struct
  open Harness
  structure S = Sparse

  fun approx xs ys = List.length xs = List.length ys andalso
    List.all (fn (a,b) => Real.abs (a - b) <= 1E~9) (ListPair.zip (xs, ys))
  fun approx2 xss yss = List.length xss = List.length yss andalso
    List.all (fn (a,b) => approx a b) (ListPair.zip (xss, yss))

  fun run () =
  let
    val coo = { rows = 2, cols = 3, entries = [(0,0,1.0),(0,2,2.0),(1,1,3.0)] }
    val csr = S.fromCoo coo

    val () = section "CSR round-trip"
    val () = checkInt "entry count" (3, List.length (#entries (S.toCoo csr)))
    val () = checkInt "nnz" (3, S.nnz csr)
    val (dr, dc) = S.dims csr
    val () = checkInt "dims rows" (2, dr)
    val () = checkInt "dims cols" (3, dc)

    val () = section "get / getRow"
    val () = checkRealTol 1E~9 "get (0,0)" (1.0, S.get csr (0,0))
    val () = checkRealTol 1E~9 "get (0,2)" (2.0, S.get csr (0,2))
    val () = checkRealTol 1E~9 "get (1,1)" (3.0, S.get csr (1,1))
    val () = checkRealTol 1E~9 "get missing = 0" (0.0, S.get csr (0,1))
    val () = check "getRow 0" (approx [1.0,0.0,2.0] (S.getRow csr 0))
    val () = checkRaises "get out of range" (fn () => S.get csr (5,0))

    val () = section "fromCoo sums duplicates"
    val dup = S.fromCoo { rows = 1, cols = 1, entries = [(0,0,1.0),(0,0,2.0),(0,0,3.0)] }
    val () = checkRealTol 1E~9 "summed to 6" (6.0, S.get dup (0,0))
    val () = checkInt "one stored entry" (1, S.nnz dup)

    val () = section "fromDense / toDense round-trip"
    val d = [[1.0,0.0,2.0],[0.0,3.0,0.0]]
    val sc = S.fromDense d
    val () = checkInt "nnz drops zeros" (3, S.nnz sc)
    val () = check "toDense round-trips" (approx2 d (S.toDense sc))

    val () = section "eye / identity / diag"
    val () = check "eye 3" (approx2 [[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]] (S.toDense (S.eye 3)))
    val () = check "diag" (approx2 [[2.0,0.0],[0.0,5.0]] (S.toDense (S.diag [2.0,5.0])))

    val () = section "spmv parity vs Matrix oracle"
    val x = [1.0, 2.0, 3.0]
    val (sparse, dense) = S.denseParity csr x
    val () = check "matches dense mat-vec" (approx sparse dense)

    val () = section "transpose"
    val t = S.transpose csr
    val () = checkInt "transpose rows" (3, #rows t)
    val () = check "transpose entry (2,0)" (approx [2.0] [S.get t (2,0)])

    val () = section "scale / map"
    val () = check "scale 2" (approx2 [[2.0,0.0,4.0],[0.0,6.0,0.0]] (S.toDense (S.scale 2.0 csr)))
    val () = check "map +1 on stored" (approx2 [[2.0,0.0,3.0],[0.0,4.0,0.0]] (S.toDense (S.map (fn v => v + 1.0) csr)))

    val () = section "add / sub"
    val a = S.fromDense [[1.0,2.0],[0.0,4.0]]
    val b = S.fromDense [[5.0,0.0],[1.0,1.0]]
    val () = check "add" (approx2 [[6.0,2.0],[1.0,5.0]] (S.toDense (S.add (a,b))))
    val () = check "sub" (approx2 [[~4.0,2.0],[~1.0,3.0]] (S.toDense (S.sub (a,b))))
    val () = checkRaises "add shape mismatch" (fn () => S.add (a, csr))

    val () = section "spmm vs Matrix oracle"
    (* random-ish 3x2 * 2x4 *)
    val ad = [[1.0,2.0],[0.0,3.0],[4.0,0.0]]
    val bd = [[1.0,0.0,2.0,0.0],[0.0,5.0,1.0,1.0]]
    val sprod = S.spmm (S.fromDense ad, S.fromDense bd)
    val mprod = Matrix.toRows (Matrix.mul (Matrix.fromRows ad, Matrix.fromRows bd))
    val () = check "spmm matches dense product" (approx2 mprod (S.toDense sprod))
    val () = checkInt "spmm result rows" (3, #rows sprod)
    val () = checkInt "spmm result cols" (4, #cols sprod)
    val () = checkRaises "spmm inner mismatch"
               (fn () => S.spmm (S.fromDense ad, S.fromDense ad))

    val () = section "mulDense"
    val md = S.mulDense (S.fromDense ad) bd
    val () = check "mulDense == dense product" (approx2 mprod md)
    val () = checkRaises "mulDense inner mismatch"
               (fn () => S.mulDense (S.fromDense ad) ad)

    val () = section "spmm identity"
    val () = check "A * I = A"
               (approx2 (S.toDense (S.fromDense ad))
                        (S.toDense (S.spmm (S.fromDense ad, S.eye 2))))

  in Harness.run () end
end
