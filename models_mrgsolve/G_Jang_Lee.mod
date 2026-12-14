$PROB
Model G: Jang 2011, simplified by Lee 2022 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CLNR : 1.4 : non-renal CL, L/h
TH_CLR  : 1.42 : renal CL at reference CG, L/h
CG_REF  : 71.2 : reference CG, mL/min
TH_V0   : 10.8 : V intercept, L
TH_VW   : 7.24 : V per reference weight, L
WT_REF  : 57 : reference weight, kg

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CLNR + TH_CLR * CG / CG_REF;
double V  = TH_V0 + TH_VW * WT / WT_REF;

$TABLE
capture PRED = CENT / V;
