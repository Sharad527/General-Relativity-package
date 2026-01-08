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


RiemannCurvatureuddd::usage = "This function evaluates RiemannCurvature tensor in the form \!\(\*SubscriptBox[SuperscriptBox[\(R\), \(a\)], \(bcd\)]\)";
RiemannCurvaturedddd::usage = "This function evaluates RiemannCurvature tensor in the form \!\(\*SubscriptBox[SuperscriptBox[\(R\), \(a\)], \(bcd\)]\)";
functionriemannuddd::usage = "This object can be used in computation";
allriemanntensor::usage = "With this funciton, we get all the riemann tensor ";
RiemannTensor::usage = "This function returns the entire tensor in the form of table";


functionriccidd::usage = "This function is the internal function that calculates a single component of the Ricci tensor";
allriccitensor::usage = "Spasjdfhasjdkhfkasdhf";
RicciTdd::usage = "adsfasdf";
Ricciscalar::usage = "asdfasdf";


functionweyltensordddd::usage "weyl tensor";
allweyltensor::usage "asdf";
WeylTensordddd::usage "asdf";


covder0::usage "asdf";
allcovder0::usage "asdf";
covder0Tensor::usage "asdf";
covder1up::usage "adf";
allcovder1up::usage "asdf";
covder1upTensor::usage "";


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
functionriemannuddd[vara_,varb_,varc_,vard_]:= D[connectionfunction[vara,vard,varb],coord[[varc]]]-D[connectionfunction[vara,varc,varb],coord[[vard]]]+Sum[connectionfunction[vara,varc,vari]*connectionfunction[vari,vard,varb],{vari,Length[coord]}]-Sum[connectionfunction[vara,vard,vari]*connectionfunction[vari,varc,varb],{vari,Length[coord]}]//Simplify
RiemannCurvatureuddd[vara_,varb_,varc_,vard_]:= Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(R\), \(``\)], \(``````\)]\)=``",coord[[vara]],coord[[varb]],coord[[varc]],coord[[vard]],functionriemannuddd[vara,varb,varc,vard]]];
allriemanntensor[]:=Do[Print[StringForm["\!\(\*SubscriptBox[SuperscriptBox[\(R\), \(``\)], \(``````\)]\)=``",coord[[vari]],coord[[varj]],coord[[vark]],coord[[varl]],riemannfunctionuddd[vari,varj,vark,varl]]],{vari,1,Length[coord]},{varj,1,Length[coord]},{vark,1,Length[coord]},{varl,1,Length[coord]}]
RiemannTensor[]:=Table[functionriemannuddd[vara,varb,varc,vard],{vara,1,Length[coord]},{varb,1,Length[coord]},{varc,1,Length[coord]},{vard,1,Length[coord]}]//Simplify
RiemannCurvaturedddd[vara_,varb_,varc_,vard_]:=Sum[metric[[vara,vare]]*functionriemannuddd[vare,varb,varc,vard],{vare,1,Length[coord]}]//Simplify;
(******************************************************************************************)


(******************************************************************************************)
(*Ricci tensor*)

functionriccidd[vara_,varb_]:=Sum[D[connection[varc,vard,varb],coord[[varc]]]-D[connection[varc,varc,varb],coord[[vard]]]+Sum[connection[varc,varc,vare]*connection[vare,vard,varb],{vare,1,Length[coord]}]-Sum[connection[varc,vard,vare]*connection[vare,varc,varb],{vare,1,Length[coord]}],{varc,1,Length[coord]}]//Simplify
allriccitensor[]:=Do[Print[StringForm["\!\(\*SubscriptBox[\(R\), \(````\)]\)=``",coord[[vari]],coord[[varj]],functionriccidd[vari,varj]]],{vari,1,Length[coord]},{varj,1,Length[coord]}]
RicciTdd[]:=Table[functionriccidd[vara,varb],{vara,1,Length[coord]},{varb,1,Length[coord]}]




(* ::Subtitle:: *)
(*Ricci scalar*)


Ricciscalar[]:=Sum[inversemetric[[vari,varj]]*functionriccidd[vari,varj],{vari,1,Length[coord]},{varj,1,Length[coord]}]//Simplify


(* ::Subtitle:: *)
(*Weyl tensor*)


functionweyltensordddd[vara_,varb_,varc_,vard_]:=RiemannCurvaturedddd[vara,varb,varc,vard]-1/(Length[coord]-2) (RicciT[vard,varb]*metric[[vara,varc]]-RicciT[varc,varb]*metric[[vara,vard]]-RicciT[vard,vara]*metric[[varb,varc]]+RicciT[varc,vara]*metric[[varb,vard]])+1/((Length[coord]-1)(Length[coord]-2)) Ricciscalar(metric[[vara,varc]]*metric[[vard,varb]]-metric[[vara,vard]]*metric[[varc,varb]])//Simplify;
allweyltensor[]:=Do[Print[StringForm["\!\(\*SubscriptBox[\(W\), \(````````\)]\)=``",coord[[vari]],coord[[varj]],coord[[vark]],coord[[varl]],functionweyltensordddd[vari,varj,vark,varl]]],{vari,1,Length[coord]},{varj,1,Length[coord]},{vark,1,Length[coord]},{varl,1,Length[coord]}]
WeylTensordddd[]:=Table[functionweyltensordddd[vari,varj,vark,varl],{vari,1,Length[coord]},{varj,1,Length[coord]},{vark,1,Length[coord]},{varl,1,Length[coord]}]


(* ::Chapter:: *)
(*Covariant Derivatives*)


(* ::Subtitle:: *)
(*Covariant derivative of a scalar   covder[\[Phi],a]    =                      Subscript[D, a]\[Phi]=\!\( *)
(*\*SubscriptBox[\(\[PartialD]\), \(a\)]\[Phi]\)*)


covder0[scalarfield_,index_]:=D[scalarfield,coord[[index]]]
allcovder0[scalarfield_]:=Table[covder0[scalarfield],coord[[vara]],{vara,1,Length[coord]}]


(* ::Subtitle:: *)
(*Covariant derivative of a vector*)


(* ::Subtitle:: *)
(*coveder1up[a,V,b]                         =                  Subscript[D, a] V^b=\!\( *)
(*\*SubscriptBox[\(\[PartialD]\), \(a\)]*)
(*\*SuperscriptBox[\(V\), \(b\)]\)+Subscript[\[CapitalGamma]^b, ac] V^c*)


covder1up[vara_,vector_,varb_]:=D[vector[[varb]],coord[[vara]]]+Sum[connection[varb,vara,varc]*vector[[varc]],{varc,1,Length[coord]}]//Simplify
allcovder1up[vector_]:=Do[Print[StringForm["\!\(\*SubscriptBox[\(D\), \(``\)]\)\!\(\*SuperscriptBox[\(``\), \(``\)]\)=``",coord[[vara]],vector,coord[[varb]]]],{vara,1,Length[coord]},{varb,1,Length[coord]}]
covder1upTensor[vector_]:=Table[covder1up[vara,vector,varb],{vara,1,Length[coord]},{varb,1,Length[coord]}]


End[] (* End Private Context *)

EndPackage[] (* End Package Context *)
