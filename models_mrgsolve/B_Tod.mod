$PROB
Model B: Tod 1998 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_SEXM : 0.797 : renal factor, men
TH_SEXF : 0.64 : renal factor, women
TH_AGE  : 0.985 : age term
TH_CLNR : 1.66 : non-renal CL, L/h
TH_V1   : 8.92 : V1, L
TH_Q    : 4.43 : Q, L/h
TH_V2   : 11.4 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN

double CL = (SEX == 1 ? TH_SEXM : TH_SEXF) * 6.0 * (TH_AGE - AGE / 100.0) * WT / (88.4 * SCR) + TH_CLNR;   // printed age-linear form; SCr in umol/L
double V1 = TH_V1;
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
