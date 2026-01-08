(* ::Package:: *)

(* ::Input:: *)
(*BeginPackage["GRTools`"]*)


(* ::Input:: *)
(*connection::usage = "connection[vara,varb,varc] returns the \!\(\*SubscriptBox[SuperscriptBox[\(\[CapitalGamma]\), \(a\)], \(\(bc\)\(\\\ \)\)]\)for the given metric"*)


(* ::Input:: *)
(*allconnections::usage = "allconnections command will give you all the christoffel symbol of the given metric"*)


(* ::Input:: *)
(*Begin["`Private`"]*)


(* ::Title:: *)
(*Christoffel symbols*)


(* ::Subtitle:: *)
(* connection[a,b,c]==Subscript[\[CapitalGamma]^a, bc]=1/2 g^ad(\!\( *)
(*\*SubscriptBox[\(\[PartialD]\), \(b\)]*)
(*\*SubscriptBox[\(g\), \(dc\)]\)+\!\( *)
(*\*SubscriptBox[\(\[PartialD]\), \(c\)]*)
(*\*SubscriptBox[\(g\), \(db\)]\)-\!\( *)
(*\*SubscriptBox[\(\[PartialD]\), \(d\)]*)
(*\*SubscriptBox[\(g\), \(bc\)]\))*)


(* ::Input:: *)
(*connection[a_,b_,c_]:= 1/2 Sum[inversemetric[[a,vard]]*(D[metric[[vard,b]],coord[[c]]]+D[metric[[vard,c]],coord[[b]]]-D[metric[[c,b]],coord[[vard]]] ),{vard,1,Length[coord]}]//Simplify*)


(* ::Input:: *)
(*(*For the list of non-zero christoffel symbols use the command below*)*)


(* ::Input:: *)
(*allconnections=Do[Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(\[CapitalGamma]\), \(``\)], \(````\)]\)=``",coord[[vari]],coord[[varj]],coord[[vark]],connection[vari,varj,vark]]],{vari,1,Length[coord]},{vark,1,Length[coord]},{varj,1,Length[coord]}]*)


(* ::Input:: *)
(*End[]*)


(* ::Input:: *)
(*EndPackage[]*)
