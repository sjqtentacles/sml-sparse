structure Sparse :> SPARSE =
struct
  type coo = { rows : int, cols : int, entries : (int * int * real) list }
  type csr = { rows : int, cols : int, vals : real array, colIdx : int array, rowPtr : int array }

  exception Dim of string

  fun cmpEntry ((r1,c1,_),(r2,c2,_)) =
    case Int.compare (r1, r2) of EQUAL => Int.compare (c1, c2) | ord => ord

  fun sortEntries entries =
    let fun insert (x, []) = [x]
          | insert (x, y::ys) = if cmpEntry (x,y) = GREATER then y :: insert (x, ys) else x :: y :: ys
    in List.foldr insert [] entries end

  (* sum duplicates that are adjacent after sorting; drop explicit zeros *)
  fun coalesce sorted =
    let
      fun go [] = []
        | go [(r,c,v)] = if Real.== (v, 0.0) then [] else [(r,c,v)]
        | go ((r1,c1,v1) :: (r2,c2,v2) :: rest) =
            if r1 = r2 andalso c1 = c2
            then go ((r1,c1,v1+v2) :: rest)
            else if Real.== (v1, 0.0) then go ((r2,c2,v2) :: rest)
            else (r1,c1,v1) :: go ((r2,c2,v2) :: rest)
    in go sorted end

  fun fromCoo { rows, cols, entries } =
    let
      val () = if rows < 0 orelse cols < 0 then raise Dim "fromCoo: negative dimension" else ()
      val () = List.app (fn (r,c,_) =>
                 if r < 0 orelse r >= rows orelse c < 0 orelse c >= cols
                 then raise Dim "fromCoo: index out of range" else ()) entries
      val sorted = coalesce (sortEntries entries)
      val vals = Array.fromList (List.map (fn (_,_,v) => v) sorted)
      val colIdx = Array.fromList (List.map (fn (_,c,_) => c) sorted)
      val rowPtr = Array.array (rows + 1, 0)
      val () = List.app (fn (r,_,_) => Array.update (rowPtr, r + 1, Array.sub (rowPtr, r + 1) + 1)) sorted
      val () = List.app (fn i => Array.update (rowPtr, i, Array.sub (rowPtr, i) + Array.sub (rowPtr, i - 1)))
                        (List.tabulate (rows, fn i => i + 1))
    in { rows = rows, cols = cols, vals = vals, colIdx = colIdx, rowPtr = rowPtr } end

  fun toCoo { rows, cols, vals, colIdx, rowPtr } =
    let
      fun rowEntries r =
        let val start = Array.sub (rowPtr, r) val stop = Array.sub (rowPtr, r + 1)
        in List.tabulate (stop - start, fn k => (r, Array.sub (colIdx, start + k), Array.sub (vals, start + k))) end
    in { rows = rows, cols = cols, entries = List.concat (List.tabulate (rows, rowEntries)) } end

  (* --- construction --- *)

  fun fromDense rows =
    let
      val nr = List.length rows
      val nc = case rows of [] => 0 | r :: _ => List.length r
      val () = List.app (fn r => if List.length r <> nc then raise Dim "fromDense: ragged" else ()) rows
      val entries =
        List.concat (List.tabulate (nr, fn i =>
          let val row = List.nth (rows, i)
          in List.mapPartial (fn j =>
               let val v = List.nth (row, j)
               in if Real.== (v, 0.0) then NONE else SOME (i, j, v) end)
             (List.tabulate (nc, fn j => j))
          end))
    in fromCoo { rows = nr, cols = nc, entries = entries } end

  fun get { rows, cols, vals, colIdx, rowPtr } (r, c) =
    if r < 0 orelse r >= rows orelse c < 0 orelse c >= cols
    then raise Dim "get: out of range"
    else
      let val start = Array.sub (rowPtr, r) val stop = Array.sub (rowPtr, r + 1)
          fun loop i = if i >= stop then 0.0
                       else if Array.sub (colIdx, i) = c then Array.sub (vals, i)
                       else loop (i + 1)
      in loop start end

  fun getRow (csr : csr) r =
    let val cols = #cols csr
        val () = if r < 0 orelse r >= #rows csr then raise Dim "getRow: out of range" else ()
    in List.tabulate (cols, fn c => get csr (r, c)) end

  fun toDense (csr as { rows, cols, ... } : csr) =
    List.tabulate (rows, fn r => List.tabulate (cols, fn c => get csr (r, c)))

  fun eye n =
    if n < 0 then raise Dim "eye: negative dimension"
    else fromCoo { rows = n, cols = n, entries = List.tabulate (n, fn i => (i, i, 1.0)) }
  val identity = eye

  fun diag ds =
    let val n = List.length ds
    in fromCoo { rows = n, cols = n,
                 entries = List.tabulate (n, fn i => (i, i, List.nth (ds, i))) }
    end

  (* --- queries --- *)

  fun dims ({ rows, cols, ... } : csr) = (rows, cols)
  fun nnz ({ vals, ... } : csr) = Array.length vals

  (* --- transforms --- *)

  fun transpose csr =
    let val { rows, cols, entries } = toCoo csr
    in fromCoo { rows = cols, cols = rows, entries = List.map (fn (r,c,v) => (c,r,v)) entries } end

  fun scale s csr =
    let val { rows, cols, entries } = toCoo csr
    in fromCoo { rows = rows, cols = cols, entries = List.map (fn (r,c,v) => (r,c,s*v)) entries } end

  fun map f csr =
    let val { rows, cols, entries } = toCoo csr
    in fromCoo { rows = rows, cols = cols, entries = List.map (fn (r,c,v) => (r,c,f v)) entries } end

  fun add (a, b) =
    let
      val { rows = ra, cols = ca, entries = ea } = toCoo a
      val { rows = rb, cols = cb, entries = eb } = toCoo b
      val () = if ra <> rb orelse ca <> cb then raise Dim "add: shape mismatch" else ()
    in fromCoo { rows = ra, cols = ca, entries = ea @ eb } end

  fun sub (a, b) = add (a, scale (~1.0) b)

  (* --- products --- *)

  fun spmv { rows, cols, vals, colIdx, rowPtr } x =
    let
      val () = if List.length x <> cols then raise Dim "spmv: vector length" else ()
      val xa = Array.fromList x
      fun dotRow r =
        let val start = Array.sub (rowPtr, r) val stop = Array.sub (rowPtr, r + 1)
            fun loop (i, acc) = if i >= stop then acc else loop (i + 1, acc + Array.sub (vals, i) * Array.sub (xa, Array.sub (colIdx, i)))
        in loop (start, 0.0) end
    in List.tabulate (rows, dotRow) end

  fun spmm (a : csr, b : csr) =
    let
      val { rows = ra, cols = ca, ... } = a
      val { rows = rb, cols = cb, ... } = b
      val () = if ca <> rb then raise Dim "spmm: inner dimension" else ()
      val { entries = eb, ... } = toCoo b
      (* index B by row for quick lookup *)
      fun bRow k = List.mapPartial (fn (r,c,v) => if r = k then SOME (c,v) else NONE) eb
      val { entries = ea, ... } = toCoo a
      val products =
        List.concat (List.map (fn (i,k,av) =>
            List.map (fn (j,bv) => (i, j, av*bv)) (bRow k)) ea)
    in fromCoo { rows = ra, cols = cb, entries = products } end

  fun mulDense (csr : csr) denseRows =
    let
      val { rows, cols, ... } = csr
      val nr = List.length denseRows
      val () = if nr <> cols then raise Dim "mulDense: inner dimension" else ()
      val nc = case denseRows of [] => 0 | r :: _ => List.length r
      val () = List.app (fn r => if List.length r <> nc then raise Dim "mulDense: ragged" else ()) denseRows
      val { entries, ... } = toCoo csr
      fun cell (i, j) =
        List.foldl (fn ((r,k,v), acc) =>
            if r = i then acc + v * List.nth (List.nth (denseRows, k), j) else acc)
          0.0 entries
    in List.tabulate (rows, fn i => List.tabulate (nc, fn j => cell (i,j))) end

  fun denseParity csr x =
    let
      val sparse = spmv csr x   (* first: it checks the vector length *)
      val { rows, cols, entries } = toCoo csr
      val denseRows = List.tabulate (rows, fn r =>
        List.tabulate (cols, fn c =>
          let fun find [] = 0.0 | find ((rr,cc,v)::rest) = if rr = r andalso cc = c then v else find rest
          in find entries end))
      (* Matrix has no empty matrices; the product is then a zero vector. *)
      val dense =
        if rows = 0 orelse cols = 0 then List.tabulate (rows, fn _ => 0.0)
        else
          let
            val m = Matrix.fromRows denseRows
            val b = Matrix.fromRows [x]
            val prod = Matrix.mul (m, Matrix.transpose b)
          in List.tabulate (rows, fn i => Matrix.sub (prod, i, 0)) end
    in (sparse, dense) end
end
