$PROB
Model Y: Watanabe 2026 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL  : 2.63 : CL at reference CG, L/h
CG_REF : 63.8 : reference CG
TH_V   : 13.4 : V, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CL * CG / CG_REF;
double V  = TH_V;

$TABLE
capture PRED = CENT / V;
