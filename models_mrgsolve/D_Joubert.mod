$PROB
Model D: Joubert 1999 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CLR  : 0.254 : renal CL per 0.06*CG
TH_CLNR : 3.0 : non-renal CL, L/h
TH_V1   : 17.1 : V1, L
TH_Q    : 5.22 : Q, L/h
TH_VSS  : 55.2 : steady-state volume, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CLR * 0.06 * CG + TH_CLNR;
double V1 = TH_V1;
double Q  = TH_Q;
double V2 = TH_VSS - TH_V1;

$TABLE
capture PRED = CENT / V1;
