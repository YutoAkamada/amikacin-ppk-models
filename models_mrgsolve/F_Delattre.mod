$PROB
Model F: Delattre 2010 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CLNR : 0.77 : non-renal CL, L/h
TH_CLR  : 1.42 : renal CL at reference CG, L/h
CG_REF  : 55.5 : reference CG, mL/min
TH_V1   : 19.2 : V1, L
TH_Q    : 4.38 : Q, L/h
TH_V2   : 9.38 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CLNR + TH_CLR * CG / CG_REF;
double V1 = TH_V1;
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
