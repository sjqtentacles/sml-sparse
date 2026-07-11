(* demo.sml - build a small sparse matrix from COO triples, inspect it,
   transpose/scale/add it, and check spmv against a dense reference via CSR.
   Deterministic: no randomness, wall-clock, or environment/filesystem reads. *)

structure Sp = Sparse

fun fmtR x = Real.fmt (StringCvt.FIX (SOME 6)) (if Real.== (x, 0.0) then 0.0 else x)

fun fmtRow row = "[" ^ String.concatWith "," (List.map fmtR row) ^ "]"

fun fmtRows rows = String.concatWith "\n  " (List.map fmtRow rows)

val () = print "3x3 sparse matrix built from COO triples:\n"
val coo = { rows = 3, cols = 3,
            entries = [(0,0,4.0), (0,2,~2.0), (1,1,3.0), (2,0,1.0), (2,2,5.0)] }
val m = Sp.fromCoo coo
val () = print ("  dense:\n  " ^ fmtRows (Sp.toDense m) ^ "\n")

val (rows, cols) = Sp.dims m
val () = print ("  dims = (" ^ Int.toString rows ^ "," ^ Int.toString cols ^ ")\n")
val () = print ("  nnz  = " ^ Int.toString (Sp.nnz m) ^ "\n")
val () = print ("  get(0,2)  = " ^ fmtR (Sp.get m (0,2)) ^ "\n")
val () = print ("  getRow 2  = " ^ fmtRow (Sp.getRow m 2) ^ "\n")

val () = print "\ntranspose:\n"
val mt = Sp.transpose m
val () = print ("  " ^ fmtRows (Sp.toDense mt) ^ "\n")

val () = print "\nscale by 2.0:\n"
val m2 = Sp.scale 2.0 m
val () = print ("  " ^ fmtRows (Sp.toDense m2) ^ "\n")

val () = print "\nadd m + (m scaled by 2.0):\n"
val m3 = Sp.add (m, m2)
val () = print ("  " ^ fmtRows (Sp.toDense m3) ^ "\n")

val v = [1.0, 2.0, 3.0]
val () = print ("\nspmv against " ^ fmtRow v ^ ":\n")
val mv = Sp.spmv m v
val () = print ("  result = " ^ fmtRow mv ^ "\n")

val () = print "\nspmm m * (identity 3), should equal m:\n"
val mi = Sp.spmm (m, Sp.eye 3)
val () = print ("  " ^ fmtRows (Sp.toDense mi) ^ "\n")

val () = print "\ndenseParity check (spmv vs. dense mat-vec) on the same vector:\n"
val (viaSpmv, viaDense) = Sp.denseParity m v
val () = print ("  spmv  = " ^ fmtRow viaSpmv ^ "\n")
val () = print ("  dense = " ^ fmtRow viaDense ^ "\n")
