#!/usr/bin/env wolframscript
(* ::Package:: *)

(* SPDX-FileCopyrightText: 2024 Jonathan K. Hartlaub <contact@jkhartlaub.com>
   SPDX-License-Identifier: AGPL-3.0-only *)


(* ::Section:: *)
(*Unit tests for epsteinZeta.c*)


(* ::Subsection::Closed:: *)
(*Setup*)


(* ::Text:: *)
(*Set 0^0 in every kernel.*)


Unprotect[Power];
Power[0|0.|0*I|0.*I,0|0.|0*I|0.*I]:=1;
Power[z_,0]/;Abs[z]==0:=1;
Protect[Power];


ParallelEvaluate[
Unprotect[Power];
Power[0|0.|0*I|0.*I,0|0.|0*I|0.*I]:=1;
Power[z_,0]/;Abs[z]==0:=1;
Protect[Power];
];


(* ::Text:: *)
(*Condition number of an invertible matrix.*)


ConditionNumber[a_]:=Module[
	{sings,kappa}
	,sings=SingularValueList[a]
	;kappa=Max[sings]/Min[sings]
	;kappa
]


(* ::Subsection::Closed:: *)
(*Setup Epstein zeta reference equations*)


(* ::Text:: *)
(*Crandall function and sums in real and reciprocal space.*)


GUpper[\[Nu]_,y_]=Piecewise[{
	{-2/\[Nu],Norm[y]<10^(-64)}
	,{ExpIntegralE[1-\[Nu]/2,Pi y . y],Norm[y]<4}
	},0
];
SumReal[\[Nu]_,A_,x_,y_,L_:10]:=Total[GUpper[\[Nu],#-x]Exp[-2 Pi I*y . #]&/@(A . # & /@Tuples[Range[-L,L],Length@A])]
SumFourier[\[Nu]_,A_,x_,y_,L_:10]:=Total[GUpper[Length@A-\[Nu],#]Exp[-2 Pi I x . #]&/@(Transpose[Inverse[A]] . #+y&/@Tuples[Range[-L,L],Length@A])];


(* ::Text:: *)
(*Epstein zeta prototype.*)


Options[epsteinZeta]={InputPrecision->100,SumLim->10};
epsteinZeta[\[Nu]Ext_,AExt_,xExt_,yExt_,OptionsPattern[]]:=Module[
	{EPS,prec,sumLim,\[Nu]N,AN,xN,yN,\[Mu],sumReal,sumReci,res}
	,EPS=10^-50
	;prec=OptionValue[InputPrecision]
	;sumLim=OptionValue[SumLim]
	;\[Nu]N=N[\[Nu]Ext,prec]
	;AN=N[AExt,prec]
	;\[Mu]=Abs[Det[AN]]^(1/Length[AN])
	;AN=1/\[Mu] AN
	;xN=1/\[Mu] N[xExt,prec]
	;yN=\[Mu] N[yExt,prec]
	;If[Abs[\[Nu]N]<EPS&&Total[\[Alpha]]>0
		,res = 0
		,sumReal=SetPrecision[SumReal[\[Nu]N,AN,xN,yN,sumLim],prec]
		;sumReci=SetPrecision[SumFourier[\[Nu]N,AN,xN,yN,sumLim],prec]
		;res=SetPrecision[\[Mu]^(-\[Nu]N)\[Pi]^(\[Nu]N/2)/Gamma[\[Nu]N/2](sumReal+1/Abs[Det[AN]]sumReci),prec]
	]
	;res
]


(* ::Text:: *)
(*Analytic formulas for special cases*)


epsteinZeta[\[Nu]_,IdentityMatrix[2],{0,0}, {-1/2,-1/2}] := -4DirichletEta[\[Nu]/2]DirichletBeta[\[Nu]/2]
epsteinZeta[\[Nu]_,IdentityMatrix[2],{-1,-1}, {1/2,1/2}] := -2^(2-\[Nu]/2) (-2+2^(\[Nu]/2)) DirichletBeta[\[Nu]/2] Zeta[\[Nu]/2]
epsteinZeta[\[Nu]_,IdentityMatrix[2],{-1,-1}, {1/2,0}] := 2^(2-\[Nu]) (-2+2^(\[Nu]/2)) DirichletBeta[\[Nu]/2] Zeta[\[Nu]/2]


(* ::Text:: *)
(*Epstein zeta regularized as a difference*)


shat[\[Nu]_,A_, y_] := With[{d=Length@A},If[IntegerQ[(\[Nu]-d)/2]\[And]\[Nu]>(d-1/2),With[{k=Round[(\[Nu]-d)/2]},Pi^(k+d/2)/Gamma[k+d/2] (-1)^(k+1)/k! (Pi y . y)^k Log[Pi y . y]],Pi^(\[Nu]-d/2)*(y . y)^((\[Nu]-d)/2)*Gamma[(d-\[Nu])/2]/Gamma[\[Nu]/2]]];
epsteinZetaReg[\[Nu]_,A_,x_,y_]:=If[PossibleZeroQ@Norm[y],epsteinZeta[\[Nu],A,x,y],SetPrecision[Exp[2 Pi I x . y]epsteinZeta[\[Nu],A,x,y]-shat[\[Nu],A,y]/Abs[Det[A]],200]];


(* ::Subsection::Closed:: *)
(*Create 2D reference values*)


$MaxExtraPrecision=1000;


randRational := RandomInteger[{-10^(16), 10^(16)}]/10^(16)


(* ::Text:: *)
(*Setup test parameters.*)


maxRange = 200;
a0[i_]:= {{1,0},{0,1}}; \[Nu]0[i_] := 9/10; x0[i_] := {0,0}; y0[i_]:= {0,0};
a0[1] = {{2,0},{0,1}};(*non identity matrix*)
x0[2] = {1,0}; (*x in lattice*)
y0[3] = {1,0}; (*y in lattice*)
\[Nu]0[4] = 2; y0[4]:={0.1,0};(*\[Nu] = dimension*)
For[i = 5, i < 20, i++,
a0[i] = {{1+i/35,0},{0,1-i/35}};
\[Nu]0[i] = (randRational);
x0[i] = {(randRational/5), (randRational/5)};
y0[i] = {(randRational/10),(randRational/10)}](*diagonal-random matrices*)
For[i = 20, i < 100, i++,
a0[i] = {{1+randRational/2,randRational/10},{0,1}};
\[Nu]0[i] = (randRational);
x0[i] = {(randRational/5), (randRational/5)};
y0[i] = {(randRational/10),(randRational/10)}](*random parameters*)
a0[i_]:=IdentityMatrix[2]; x0[i_]:={0,0}; y0[i_]:={-1/2,-1/2}(*analytic formula 1*)
For[i = 100, i < 120, i++,
\[Nu]0[i]=With[{\[Nu]=randRational},If[PossibleZeroQ@(\[Nu]-2),1/2,\[Nu]]]]
a0[i_]:=IdentityMatrix[2]; x0[i_]:={-1,-1}; y0[i_]:={1/2,1/2}(*analytic formula 2*)
For[i = 100, i < 120, i++,
\[Nu]0[i]=With[{\[Nu]=randRational},If[PossibleZeroQ@(\[Nu]-2),1/2,\[Nu]]]]
a0[i_]:=IdentityMatrix[2]; x0[i_]:={-1,-1}; y0[i_]:={1/2,0}(*analytic formula 3*)
For[i = 100, i < 120, i++,
\[Nu]0[i]=With[{\[Nu]=randRational},If[PossibleZeroQ@(\[Nu]-2),1/2,\[Nu]]]]


(* ::Text:: *)
(*Setup test parameters.*)


maxRange = 200;
a0[i_]:= {{1,0},{0,1}}; \[Nu]0[i_] := 9/10; x0[i_] := {0,0}; y0[i_]:= {0,0};
a0[1] = {{2,0},{0,1}};(*non identity matrix*)
x0[2] = {1,0}; (*x in lattice*)
y0[3] = {1,0}; (*y in lattice*)
\[Nu]0[4] = 2; y0[4]:={0.1,0};(*\[Nu] = dimension*)
For[i = 5, i < 20, i++,
a0[i] = {{1+i/35,0},{0,1-i/35}};
\[Nu]0[i] = (randRational);
x0[i] = {(randRational/5), (randRational/5)};
y0[i] = {(randRational/10),(randRational/10)}](*diagonal-random matrices*)
For[i = 20, i < 100, i++,
a0[i] = {{1+randRational/2,randRational/10},{0,1}};
\[Nu]0[i] = (randRational);
x0[i] = {(randRational/5), (randRational/5)};
y0[i] = {(randRational/10),(randRational/10)}](*random parameters*)
a0[i_]:=IdentityMatrix[2]; x0[i_]:={0,0}; y0[i_]:={-1/2,-1/2}(*analytic formula 1*)
For[i = 100, i < 120, i++,
\[Nu]0[i]=With[{\[Nu]=randRational},If[PossibleZeroQ@(\[Nu]-2),1/2,\[Nu]]]]
a0[i_]:=IdentityMatrix[2]; x0[i_]:={-1,-1}; y0[i_]:={1/2,1/2}(*analytic formula 2*)
For[i = 100, i < 120, i++,
\[Nu]0[i]=With[{\[Nu]=randRational},If[PossibleZeroQ@(\[Nu]-2),1/2,\[Nu]]]]
a0[i_]:=IdentityMatrix[2]; x0[i_]:={-1,-1}; y0[i_]:={1/2,0}(*analytic formula 3*)
For[i = 100, i < 120, i++,
\[Nu]0[i]=With[{\[Nu]=randRational},If[PossibleZeroQ@(\[Nu]-2),1/2,\[Nu]]]]


(* ::Text:: *)
(*Generate reference values*)


epsteinZetaRef=N[ParallelTable[With[{zeta=N[epsteinZeta[\[Nu]0[i],a0[i],x0[i],y0[i]],30]},{Re[\[Nu]0[i]], Im[\[Nu]0[i]], a0[i][[1,1]],a0[i][[1,2]], a0[i][[2,1]], a0[i][[2,2]], x0[i][[1]], x0[i][[2]], y0[i][[1]], y0[i][[2]], Re[zeta], Im[zeta]}], {i,Range[maxRange]}], 16];
epsteinZetaRegRef=N[ParallelTable[With[{zeta=N[epsteinZetaReg[\[Nu]0[i],a0[i],x0[i],y0[i]],30]},{Re[\[Nu]0[i]], Im[\[Nu]0[i]], a0[i][[1,1]],a0[i][[1,2]], a0[i][[2,1]], a0[i][[2,2]], x0[i][[1]], x0[i][[2]], y0[i][[1]], y0[i][[2]], Re[zeta], Im[zeta]}], {i,Range[maxRange]}], 16];


(* ::Text:: *)
(*Save reference values to file*)


SetDirectory[NotebookDirectory[]];
Export["csv/epsteinZeta_ref.csv",epsteinZetaRef];
Export["csv/epsteinZetaReg_ref.csv",epsteinZetaRegRef];


(* ::Subsection::Closed:: *)
(*Test varied matrices*)


(* ::Text:: *)
(*Setup seed an precision.*)


SeedRandom[42];


(* ::Text:: *)
(*Generate special 2D reference values.*)


matrixTestData2D={
	{{1,2},{0,1}}
	,{{1,0},{2,1}}
	,{{0,2},{1,0}}
	,{{0,1},{1,1}}
	,{{1,1},{1,0}}
	,{{0,2},{1,1}}
	,{{1,1},{2,0}}
	,{{0,1},{1,1}}
};


(* ::Text:: *)
(*Generate random 2D matrix reference values.*)


While[Length[matrixTestData2D]<75
	,temp=RandomInteger[{-10^(16), 10^(16)},{2,2}]/10^15
	;If[ConditionNumber[temp]<10
		,AppendTo[matrixTestData2D,temp]
	]
	;Clear[temp]
]


(* ::Text:: *)
(*Generate random 3D matrix reference values.*)


matrixTestData3D={};
While[Length[matrixTestData3D]<25
	,temp=RandomInteger[{-10^(16), 10^(16)},{3,3}]/10^15
	;If[ConditionNumber[temp]<10
		,AppendTo[matrixTestData3D,temp]
	]
	;Clear[temp]
]


(* ::Text:: *)
(*Combine matrix data.*)


matrixTestData=Join[matrixTestData2D,matrixTestData3D];


(* ::Text:: *)
(*Generate zeta reference values.*)


epsteinZetaRandomMatricesRef=ParallelTable[
	BlockRandom[
		SeedRandom[i]
		;Module[{d,\[Nu],a,x,y,zeta}
			,a=matrixTestData[[i]]
			;d=Length[a]
			;\[Nu]=RandomInteger[{-10^(16), 10^(16)}]/10^16
			;x=a . RandomInteger[{-10^(16), 10^(16)},{d}]/10^16/2
			;y=Inverse[Transpose[a]] . RandomInteger[{-10^(16), 10^(16)},{d}]/10^16/2
			;zeta=epsteinZeta[\[Nu],a,x,y]
			;Flatten[Join[{d},N@{\[Nu],a,x,y,Re[zeta],Im[zeta]}]]
		]
	]
	,{i,Length@matrixTestData}
];


(* ::Text:: *)
(*Check near-lattice points.*)


epsteinZetaNearLatticeRef=Flatten[Table[
    Module[{x,y,zeta}
	    ,x=a . {5,-3}+{3,-1}/2^11
	    ;y={1/8,-3/16}
	    ;zeta=epsteinZeta[\[Nu],a,x,y]
	    ;Flatten[Join[{2},N@{\[Nu],a,x,y,Re[zeta],Im[zeta]}]]
    ]
    ,{a,{{{3/2,0},{0,1}},{{1,1/2},{0,7/8}},{{5/4,-1/4},{3/8,1}}}}
    ,{\[Nu],{17/2,51/4,20}}
],1];


(* ::Text:: *)
(*Check near-reciprocal-lattice points .*)


epsteinZetaNearReciLatticeRef=Flatten[Table[
    Module[{x,y,zeta}
	    ,x={1/8,-3/16}
	    ;y=Round[(Inverse[Transpose[a]] . {5,-3}+{3,-1}/2^11)*2^11]/2^11
	    ;zeta=epsteinZeta[\[Nu],a,x,y]
	    ;Flatten[Join[{2},N@{\[Nu],a,x,y,Re[zeta],Im[zeta]}]]
    ]
    ,{a,{{{3/2,0},{0,1}},{{1,1/2},{0,7/8}},{{5/4,-1/4},{3/8,1}}}}
    ,{\[Nu],{-3/2,1/2,5/4}}
],1];


(* ::Text:: *)
(*Combine reference values.*)


epsteinZetaVariedMatricesRef=Join[epsteinZetaRandomMatricesRef,epsteinZetaNearLatticeRef,epsteinZetaNearReciLatticeRef];


(* ::Text:: *)
(*Save reference values to file*)


Export[NotebookDirectory[]<>"csv/epsteinZeta_varied_matrices_ref.csv",epsteinZetaVariedMatricesRef];


(* ::Text:: *)
(*Increase precision in parallel table for high-precision singularity subtraction.*)


ParallelEvaluate[$MaxExtraPrecision=1000];


(* ::Text:: *)
(*Generate regularized reference values.*)


epsteinZetaRegRandomMatricesRef=ParallelTable[
	BlockRandom[
		SeedRandom[i]
		;Module[{d,\[Nu],a,x,y,zeta}
			,a=matrixTestData[[i]]
			;d=Length[a]
			;\[Nu]=RandomInteger[{-10^(16), 10^(16)}]/10^16
			;x=a . RandomInteger[{-10^(16), 10^(16)},{d}]/10^16/2
			;y=Inverse[Transpose[a]] . RandomInteger[{-10^(16), 10^(16)},{d}]/10^16/2
			;zeta=epsteinZetaReg[\[Nu],a,x,y]
			;Flatten[Join[{d},N@{\[Nu],a,x,y,Re[zeta],Im[zeta]}]]
		]
	]
	,{i,Length@matrixTestData}
];


(* ::Text:: *)
(*Check x and y close to the boundary of the (reciprocal) elementary lattice cell for lattice matrices with a long row of the inverse or a long column. Needs a larger SumLim.*)


SetOptions[epsteinZeta,SumLim->20];
epsteinZetaRegCellBoundaryRef=Table[
	With[{\[Nu]=c[[1]],a=c[[2]],x=c[[2]] . c[[3]],y=Inverse[Transpose[c[[2]]]] . c[[4]]}
		,With[{zeta=epsteinZetaReg[\[Nu],a,x,y]},Flatten[Join[{3},N@{\[Nu],a,x,y,Re[zeta],Im[zeta]}]]]
	]
	,{c,{
		{1/2,{{1,0,0},{1,1/4,0},{1,0,1/4}},{-5/64,13/32,31/64},{-31/64,3/16,-9/32}}
		,{-3/2,{{1,-4,-4},{0,4,0},{0,0,4}},{-31/64,3/32,-15/64},{-21/64,17/64,31/64}}
	}}
];
SetOptions[epsteinZeta,SumLim->10];


(* ::Text:: *)
(*Save reference values to file*)


SetDirectory[NotebookDirectory[]];
Export["csv/epsteinZetaReg_random_matrices_ref.csv",Join[epsteinZetaRegRandomMatricesRef,epsteinZetaRegCellBoundaryRef]];
