// Compute period matrix tau via polarization matrix M
PerMat:=function(M,omega,omega2,a) 
    beta:=M[1,2];
    z1:=(beta*omega)[2]/omega2[2];
    z2:=beta[2]/omega2[2];
    z3:=((beta*omega)[1]-(beta*omega)[2]*omega2[1]/omega2[2])/a;
    z4:=(beta[1]-beta[2]*omega2[1]/omega2[2])/a;
    M1:=Matrix(IntegerRing(),[[0,-z3],[z3,0]]);
    M2:=Matrix(IntegerRing(),[[M[1,1],z1],[z4,M[2,2]]]);
    M3:=-Transpose(M2);
    M4:=Matrix(IntegerRing(),[[0,z2],[-z2,0]]);
    T:=BlockMatrix(2,2,[M1,M2,M3,M4]);
    J,B:=FrobeniusFormAlternating(T);
    P:=Transpose(B);
    P1:=Submatrix(P,1,1,2,2);
    P2:=Submatrix(P,1,3,2,2);
    P3:=Submatrix(P,3,1,2,2);
    P4:=Submatrix(P,3,3,2,2);
    Tau0:=Matrix(2,2,[omega,0,0,omega2/a]);
    return (Tau0*P2+P4)^(-1)*(Tau0*P1+P3);
end function;

// Setup for polarization matrix M
QF<u>:=QuadraticField(-51); 
omega:=(1+u)/2;
h:=2;
omega2:=omega+1;
a:=3;
alpha1:=2;
alpha2:=9;
beta:=2*omega2-3;
M:=Matrix(2,2,[alpha1,beta,ComplexConjugate(beta)/a,alpha2]);
Tau:=PerMat(M,omega,omega2,a);

// Convert tau to high-precision complex matrix for computing Rosenhain invariant approximations
Prec:=300;
SetDefaultRealField(RealField(Prec));
CF<I>:=ComplexField(Prec);
QPR<X>:=PolynomialRing(RationalField());
TauCF:=ChangeRing(Tau,CF);
LambdaAppSet:=Setseq(RosenhainInvariants(TauCF)); 

// Use LLL algorithm to find the minimal polynomials of the Rosenhain invariants
Mf:=[MinimalPolynomial(lambda,6*h) : lambda in LambdaAppSet];
for j:=1 to 2 do
    for i:=1 to 3-j do
        d1:=Degree(Mf[i]);
        d2:=Degree(Mf[i+1]);
        if (d1 gt d2) or ((d1 eq d2) and (Coefficient(Mf[i], d1) gt Coefficient(Mf[i+1], d2))) then
            Mf[i],Mf[i+1]:=Mf[i+1],Mf[i];
            LambdaAppSet[i],LambdaAppSet[i+1]:=LambdaAppSet[i+1],LambdaAppSet[i];
        end if;
    end for;      
end for;
Mf;

// Identify the root index of Rosenhain invariant in its minimal polynomial
RLF<w>:= OptimizedRepresentation(NumberField(Mf[3]));
LPR<x> := PolynomialRing(RLF);
eps:=10^(-10);
LambdaSet:= [];
for i:=1 to 3 do
    minpoly:=Mf[i];
    deg:=Degree(minpoly);
    roots:=Roots(LPR!(minpoly));
    for j:=1 to deg do
        if Abs(Conjugates(roots[j][1])[1]-LambdaAppSet[i]) lt eps then 
            Append(~LambdaSet,roots[j][1]); 
        end if;
    end for;
end for;

// Generate a genus 2 curve for the given polarization
f_RL:=x*(x-1)*&*{x-lambda : lambda in LambdaSet};
CR := HyperellipticCurve(f_RL);
G2:=G2Invariants(CR);
C,G:=HyperellipticCurveFromG2Invariants(G2);
G;
C;
RLF;

// Fix the field of moduli
f:=HyperellipticPolynomials(C);
Const:=Coefficient(f,0);
MfC:=MinimalPolynomial(Const);
if Degree(MfC) eq 1 then 
    for i := 1 to 3 do
        printf "g_%o = %o\n", i, G2[i];
    end for;
    quit; 
end if; 
FLC<Y>:=NumberField(MfC);
FLC_min<v>, phi:=OptimizedRepresentation(FLC);
Gal := Automorphisms(FLC_min);

// Identify Cardona–Quer invariants of the curve as algebraic numbersPrint 
for i := 1 to 3 do
    Coef:=G2[i];
    MfC:=MinimalPolynomial(Coef); 
    if Degree(MfC) eq 1 then 
        printf "g_%o = %o\n", i, Coef;
        continue; 
    end if;
    FC<YY>:=NumberField(MfC);
    flag, phi := IsIsomorphic(FC, FLC_min);
    if flag then
        gi:=phi(YY);
        eps:=10^(-10);
        for sigma in Gal do
            gi2:=sigma(gi);
            if Abs((Conjugates(gi2))[1]-Conjugates(Coef)[1]) lt eps then     
                printf "g_%o = %o\n", i, gi2;
                break;
            end if;
        end for;
    else
        print "Error!";
    end if;
end for;

// Identify coefficients of the curve equation as algebraic numbers
for i := 6 to 0 by -1 do
    Coef:=Coefficient(f,i);
    MfC:=MinimalPolynomial(Coef);
    if Degree(MfC) eq 1 then continue; end if;
    FC<YY>:=NumberField(MfC);
    flag, phi := IsIsomorphic(FC, FLC_min);
    if flag then
        Coef_min:=phi(YY);
        eps:=10^(-10);
        for sigma in Gal do
            Coef_min2:=sigma(Coef_min);
            if Abs(Conjugates(Coef_min2)[1]-Conjugates(Coef)[1]) lt eps then     
                printf "a_%o = %o\n", i, Coef_min2;
                break;
            end if;
        end for;
    else
        print "Error!";
    end if;
end for;
FLC_min;