$PROB
Model E: Romano (hematologic) 1999 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL   : 1.11 : CL per 0.06*CG
TH_AML  : 0.2 : AML effect on CL
AML     : 0 : AML status (set to 0, unconfirmed)
TH_V    : 0.373 : V, L/kg
TH_HYPO : 0.304 : fractional increase of V with hypoalbuminemia
ALB_CUT : 3.5 : hypoalbuminemia cut-off, g/dL

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CL * 0.06 * CG * (1 + TH_AML * AML);
double V  = TH_V * WT * (1 + TH_HYPO * (ALB < ALB_CUT ? 1.0 : 0.0));

$TABLE
capture PRED = CENT / V;
