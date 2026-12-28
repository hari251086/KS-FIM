(* Evaluates every Input cell of a notebook in order, as the front end would
   (ToExpression of the cell's boxes in StandardForm), prints each result
   with its timing, and writes a copy of the notebook with Output cells.
   Paths come from the environment: NB_IN, NB_OUT. Runner symbols live in
   Runner` so that the notebook's ClearAll["Global`*"] cannot touch them.
   Usage (Mathematica 10.0+ kernel, no front end needed), from the repo root:
     set NB_IN and NB_OUT, then run
     math -noprompt -run '<<"tools/run_notebook.wls"; Exit[]'
   Each Input cell must hold one expression: ToExpression of StandardForm
   boxes keeps only one, as the front end does. *)
Begin["Runner`"];
SetOptions[$Output, FormatType -> OutputForm];
SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1}];
Print["threads: ", SystemOptions["ParallelOptions"]];
nbIn = Environment["NB_IN"];
nbOut = Environment["NB_OUT"];
nb = Get[nbIn];
cells = First[nb];
newCells = {};
total = AbsoluteTime[];
Do[
  c = cells[[k]];
  AppendTo[newCells, c];
  If[MatchQ[c, Cell[_BoxData, "Input", ___]],
    bx = c[[1]];
    t = First[AbsoluteTiming[
        res = Block[{$Context = "Global`", $ContextPath = {"System`", "Global`"}},
          ToExpression[bx, StandardForm]]]];
    Print["[", k, "] ", NumberForm[t, {6, 2}], " s  ",
      If[res === Null, "(no output)", ToString[Short[res, 4], InputForm]]];
    If[res =!= Null,
      AppendTo[newCells, Cell[BoxData[ToBoxes[res, StandardForm]], "Output"]]]],
  {k, Length[cells]}];
Print["total ", NumberForm[AbsoluteTime[] - total, {6, 1}], " s"];
Export[nbOut, Notebook[newCells], "NB"];
Print["wrote ", nbOut];
End[];
