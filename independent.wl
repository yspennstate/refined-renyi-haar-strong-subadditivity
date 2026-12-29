(* Standalone Wolfram Language calculations, no connections or credentials.
   Record product, UTC time and return value separately when running remotely. *)
ClearAll[p, y, h0, d, upper, ric, mom, g, gap];
h0 = (p^2 - 1)/(2 p - 1);
d = (p - 2)/(2 p - 1);
upper = h0/(1 - d y);
ric = 2 p upper - y upper^2 - p^2 + 1;
{
 Factor[(h0 - p D[h0, p])/2],
 Factor[ric - h0 - y h0 (2 p d (1 - d y) - h0)/(1 - d y)^2],
 Reduce[3 <= p <= 2 + Sqrt[3] && 0 < y < 1 && ric >= 2, {p,y}, Reals],
 Reduce[p >= 3 && h0 > 2, p, Reals]
} // Print;
(* Direct Marchenko-Pastur quadrature independent of the proof and 2F1 *)
mom[order_?NumericQ, c_?NumericQ, j_Integer] :=
  NIntegrate[(2/Pi) Sin[x]^2 ((1 - Sqrt[c])^2 + 4 Sqrt[c] Sin[x/2]^2)^(order - 1)
    If[j == 0, 1, Log[(1 - Sqrt[c])^2 + 4 Sqrt[c] Sin[x/2]^2]],
    {x, 0, Pi}, WorkingPrecision -> 60, AccuracyGoal -> 42, PrecisionGoal -> 42];
g[a_?NumericQ, c_?NumericQ] := With[{v = mom[a, c, 0]}, Log[v] - a mom[a, c, 1]/v + Log[c]/2];
gap[a_?NumericQ] := 2 (g[a, 1] - g[a, 1/4]);
Print[N[Table[{a, gap[a]}, {a, {3, 4, 4189/1000, 5}}], 30]];
Print[FindRoot[gap[p] == 0, {p, 4, 5}, WorkingPrecision -> 45, AccuracyGoal -> 28, PrecisionGoal -> 28]];

