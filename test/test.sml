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

    (* checkRaises accepts any exception; these must be Sparse.Dim itself *)
    fun checkDim name thunk =
      checkBool name (true, (ignore (thunk ()); false) handle S.Dim _ => true | _ => false)
    fun coo22 e = S.fromCoo { rows = 2, cols = 2, entries = [(0,0,1.0), e] }

    val () = section "fromCoo rejects entries outside the matrix"
    val () = checkDim "row -1" (fn () => coo22 (~1,0,9.0))
    val () = checkDim "row = rows" (fn () => coo22 (2,0,9.0))
    val () = checkDim "col -1" (fn () => coo22 (0,~1,9.0))
    val () = checkDim "col = cols" (fn () => coo22 (0,2,9.0))
    val () = checkDim "explicit zero outside" (fn () => coo22 (0,2,0.0))
    val () = checkInt "last cell is inside" (2, S.nnz (coo22 (1,1,9.0)))
    val () = checkDim "negative rows" (fn () => S.fromCoo { rows = ~1, cols = 1, entries = [] })
    val () = checkDim "negative cols" (fn () => S.fromCoo { rows = 1, cols = ~1, entries = [] })
    val () = checkDim "eye -1" (fn () => S.eye ~1)
    val () = checkBool "eye 0 is empty" (true, S.dims (S.eye 0) = (0, 0))

    val () = section "Dim on ragged, out-of-range and empty input"
    val row2 = S.fromDense [[1.0,1.0]]
    val () = checkDim "mulDense, short later row" (fn () => S.mulDense row2 [[1.0,2.0],[3.0]])
    val () = checkDim "mulDense, long later row" (fn () => S.mulDense row2 [[1.0],[3.0,4.0]])
    val () = check "mulDense, rectangular" (approx2 [[4.0,6.0]] (S.mulDense row2 [[1.0,2.0],[3.0,4.0]]))
    val noCols = S.fromCoo { rows = 2, cols = 0, entries = [] }
    val () = checkDim "getRow past the end, no columns" (fn () => S.getRow noCols 2)
    val () = checkDim "getRow -1, no columns" (fn () => S.getRow noCols ~1)
    val () = checkInt "getRow in range, no columns" (0, List.length (S.getRow noCols 1))
    val () = checkDim "denseParity, bad vector length" (fn () => S.denseParity (S.fromDense [[1.0,2.0]]) [1.0])
    fun parity name (want, m, v) =
      check name ((let val (s, d) = S.denseParity m v in approx want s andalso approx want d end)
                  handle _ => false)
    val () = parity "denseParity, 0x0" ([], S.fromDense [], [])
    val () = parity "denseParity, 2x0" ([0.0,0.0], noCols, [])
    val () = parity "denseParity, 0x2" ([], S.fromCoo { rows = 0, cols = 2, entries = [] }, [1.0,2.0])

    val () = section "Sparse: properties (sml-check, seed 0wx1)"
    val seed : Check.seed = 0wx1

    (* Reals are always shown via a FIXED-DECIMAL formatter (never
       Real.toString) so MLton and Poly/ML render identical counterexamples. *)
    fun fmtR r =
      let val r = if Real.== (r, 0.0) then 0.0 else r  (* normalize ~0.0 *)
      in Real.fmt (StringCvt.FIX (SOME 6)) r end

    val smallReal = Check.realRange (~20.0, 20.0)

    fun showMat m =
      "[" ^ String.concatWith ";"
              (List.map (fn row => String.concatWith "," (List.map fmtR row)) m)
      ^ "]"

    (* A dense matrix of generated dims (1..4 each way) with modest-range
       entries; kept small so this stays fast and overflow-free. *)
    val genDims = Check.tuple2 (Check.choose (1, 4), Check.choose (1, 4))
    fun genMatrixOfDims (r, c) = Check.listOfLen r (Check.listOfLen c smallReal)
    val genMat =
      Check.bind genDims
        (fn (r, c) => Check.map (fn m => (r, c, m)) (genMatrixOfDims (r, c)))
    fun showGenMat (r, c, m) =
      "dims=" ^ Int.toString r ^ "x" ^ Int.toString c ^ " " ^ showMat m

    (* Two matrices sharing the SAME generated dims, for add/sub. *)
    val genMatPair =
      Check.bind genDims (fn (r, c) =>
        Check.bind (genMatrixOfDims (r, c)) (fn m1 =>
          Check.map (fn m2 => (r, c, m1, m2)) (genMatrixOfDims (r, c))))
    fun showGenMatPair (r, c, m1, m2) =
      "dims=" ^ Int.toString r ^ "x" ^ Int.toString c
      ^ " A=" ^ showMat m1 ^ " B=" ^ showMat m2

    (* fromDense (S.toDense m) reproduces m exactly (up to float tolerance). *)
    val () =
      Harness.check "prop: fromDense/toDense round-trips"
        (case Check.quickCheck
                (Check.forAll genMat showGenMat
                   (fn (_, _, m) => approx2 m (S.toDense (S.fromDense m)))) of
             Check.Passed _ => true
           | Check.Failed _ => false)

    (* transpose is its own inverse. *)
    val () =
      Harness.check "prop: transpose (transpose m) = m"
        (case Check.quickCheck
                (Check.forAll genMat showGenMat
                   (fn (_, _, m) =>
                      approx2 m
                        (S.toDense (S.transpose (S.transpose (S.fromDense m)))))) of
             Check.Passed _ => true
           | Check.Failed _ => false)

    (* scale k matches a naive elementwise multiply by k. *)
    val () =
      Harness.check "prop: scale matches naive elementwise scale"
        (case Check.quickCheck
                (Check.forAll (Check.tuple2 (genMat, smallReal))
                   (fn (gm, k) => showGenMat gm ^ " k=" ^ fmtR k)
                   (fn ((_, _, m), k) =>
                      approx2 (List.map (List.map (fn x => x * k)) m)
                              (S.toDense (S.scale k (S.fromDense m))))) of
             Check.Passed _ => true
           | Check.Failed _ => false)

    (* add matches a naive elementwise reference on same-shaped matrices. *)
    val () =
      Harness.check "prop: add matches naive elementwise addition"
        (case Check.quickCheck
                (Check.forAll genMatPair showGenMatPair
                   (fn (_, _, m1, m2) =>
                      approx2 (ListPair.map (ListPair.map op+) (m1, m2))
                              (S.toDense (S.add (S.fromDense m1, S.fromDense m2))))) of
             Check.Passed _ => true
           | Check.Failed _ => false)

    (* fromCoo sums duplicate (row,col) entries -- cross-checked against a
       naive fold-based reference over the same input triples. *)
    val genTriples =
      Check.listOf (Check.tuple3 (Check.choose (0, 2), Check.choose (0, 2), smallReal))
    fun showTriples ts =
      "[" ^ String.concatWith ","
              (List.map (fn (i, j, v) =>
                           "(" ^ Int.toString i ^ "," ^ Int.toString j ^ "," ^ fmtR v ^ ")")
                        ts)
      ^ "]"
    fun naiveSum triples i j =
      List.foldl (fn ((ti, tj, tv), acc) => if ti = i andalso tj = j then acc + tv else acc)
                 0.0 triples

    val () =
      Harness.check "prop: fromCoo sums duplicate entries at each position"
        (case Check.quickCheck
                (Check.forAll genTriples showTriples
                   (fn triples =>
                      let val csr = S.fromCoo { rows = 3, cols = 3, entries = triples }
                      in List.all
                           (fn i => List.all
                                      (fn j => Real.abs (S.get csr (i, j) - naiveSum triples i j)
                                               <= 1E~9)
                                      [0, 1, 2])
                           [0, 1, 2]
                      end)) of
             Check.Passed _ => true
           | Check.Failed _ => false)

  in Harness.run () end
end
