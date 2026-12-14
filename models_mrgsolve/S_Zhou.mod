$PROB
Model S: Zhou 2026 (from Kato 2017) (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL  : 2.41 : CL at reference CG, L/h
CG_REF : 60 : reference CG
TH_VW  : 10.7 : V per reference weight, L
WT_REF : 49.5 : reference weight
TH_V0  : 7.72 : V intercept, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CL * CG / CG_REF;
double V  = TH_VW * WT / WT_REF + TH_V0;

$TABLE
capture PRED = CENT / V;
