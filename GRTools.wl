(* ::Package:: *)

(* ::Package:: *)
(**)


BeginPackage["GRTools`"]


(* PUBLIC SECTION: Declare the functions you want to use *)
connection::usage = "connection calculates the \!\(\*SubscriptBox[SuperscriptBox[\(\[CapitalGamma]\), \(a\)], \(bc\)]\) for the given metric";
InputCoordinates::usage = "BY inputing the coordinates, the dimension of the spacetime as well as the topology is inherently assumed";
InputMetric::usage = "Since all the information about the spacetime is in the metric, we input the metric into the package using this command";

connectionfunction::usage = "This object will be used in computation";
allconnection::usage = "This function does not take any input since metric and coordinates are already  defined. This functions lists all the christoffel symbols for that coordinate and metric";
connectiontable::usage = "This is table which can be created if connection is being used repeatedly";


RiemannCurvature::usage = "This function evaluates RiemannCurvature tensor in the form \!\(\*SubscriptBox[SuperscriptBox[\(R\), \(a\)], \(bcd\)]\)";
riemannfunctionuddd::usage = "This object can be used in computation";
allriemanntensor::usage = "With this funciton, we get all the riemann tensor ";
RiemannTensor::usage = "This function returns the entire tensor in the form of table";


Begin["`Private`"]


(* PRIVATE SECTION: The actual code goes here *)
(* We need the coordinates and metric *)
coord = Null;
InputCoordinates[c_?ArrayQ]:=(coord = c;Print["The coordinates being used for the given manifold is: ", c]);

metric = Null;
InputMetric[m_?MatrixQ]:=(metric = m; Print["The metric for the manifold is: ", MatrixForm[m]];inversemetric = Inverse[metric];);




(******************************************************************************************)
(*We need christoffel symbol*)
(*connection[vara_,varb_,varc_] := Module[{inversemetric=Inverse[metric]},1/2 Sum[inversemetric[[vara,vard]]*(D[metric[[vard,varb]],coord[[varc]]]+D[metric[[vard,varc]],coord[[varb]]]-D[metric[[varc,varb]],coord[[vard]]] ),{vard,1,Length[coord]}]//Simplify];*)
connection[vara_,varb_,varc_]:=Module[{thisconnection},thisconnection = 1/2 Sum[inversemetric[[vara,vard]]*(D[metric[[vard,varb]],coord[[varc]]]+D[metric[[vard,varc]],coord[[varb]]]-D[metric[[varc,varb]],coord[[vard]]] ),{vard,1,Length[coord]}]//Simplify;Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(\[CapitalGamma]\), \(``\)], \(````\)]\)=``",coord[[vara]],coord[[varb]],coord[[varc]],thisconnection]]]
(******************************************************************************************)

connectionfunction[a_,b_,c_]:= 1/2 Sum[inversemetric[[a,vard]]*(D[metric[[vard,b]],coord[[c]]]+D[metric[[vard,c]],coord[[b]]]-D[metric[[c,b]],coord[[vard]]] ),{vard,1,Length[coord]}]//Simplify;
allconnection[]:= Do[Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(\[CapitalGamma]\), \(``\)], \(````\)]\)=``",coord[[vari]],coord[[varj]],coord[[vark]],connectionfunction[vari,varj,vark]]],{vari,1,Length[coord]},{vark,1,Length[coord]},{varj,1,Length[coord]}]
connectiontable[]:= Table[connectionfunction[vara,varb,varc],{vara,1,Length[coord]},{varb,1,Length[coord]},{varc,1,Length[coord]}]
(******************************************************************************************)


(*The first thing to do now is curvature tensor*)
(******************************************************************************************)
RiemannCurvature[vara_,varb_,varc_,vard_]:= Module[{thistensor},thistensor = D[connectionfunction[vara,vard,varb],coord[[varc]]]-D[connectionfunction[vara,varc,varb],coord[[vard]]]+Sum[connectionfunction[vara,varc,vari]*connectionfunction[vari,vard,varb],{vari,Length[coord]}]-Sum[connectionfunction[vara,vard,vari]*connectionfunction[vari,varc,varb],{vari,Length[coord]}]//Simplify; Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(R\), \(``\)], \(``````\)]\)=``",coord[[vara]],coord[[varb]],coord[[varc]],coord[[vard]],thistensor]]];
riemannfunctionuddd[vara_,varb_,varc_,vard_]:= D[connectionfunction[vara,vard,varb],coord[[varc]]]-D[connectionfunction[vara,varc,varb],coord[[vard]]]+Sum[connectionfunction[vara,varc,vari]*connectionfunction[vari,vard,varb],{vari,Length[coord]}]-Sum[connectionfunction[vara,vard,vari]*connectionfunction[vari,varc,varb],{vari,Length[coord]}]//Simplify
allriemanntensor[]:=Do[Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(R\), \(``\)], \(``````\)]\)=``",coord[[vari]],coord[[varj]],coord[[vark]],coord[[varl]],riemannfunctionuddd[vari,varj,vark,varl]]],{vari,1,Length[coord]},{varj,1,Length[coord]},{vark,1,Length[coord]},{varl,1,Length[coord]}]
RiemannTensor[]:=Table[D[connection[vara,vard,varb],coord[[varc]]]-D[connection[vara,varc,varb],coord[[vard]]]+Sum[connection[vara,varc,vari]*connection[vari,vard,varb],{vari,Length[coord]}]-Sum[connection[vara,vard,vari]*connection[vari,varc,varb],{vari,Length[coord]}],{vara,1,Length[coord]},{varb,1,Length[coord]},{varc,1,Length[coord]},{vard,1,Length[coord]}]//Simplify
(******************************************************************************************)


(******************************************************************************************)









End[] (* End Private Context *)

EndPackage[] (* End Package Context *)
