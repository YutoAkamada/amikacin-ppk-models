$PROB
Model Q: Drager 2026 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 4.3 : CL, L/h
TH_CLE   : 1.18 : exponent of eGFR
EGFR_REF : 100 : reference eGFR
TH_V1    : 15.5 : V1, L
TH_Q     : 0.75 : Q, L/h
TH_V2    : 8.6 : V2, L
WT_REF   : 70 : reference weight

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double K21 = SEX == 1 ? 0.9 : 0.7;
double A21 = SEX == 1 ? -0.302 : -0.241;
double EGFR21 = 142.0 * pow(fmin(SCR / K21, 1.0), A21) * pow(fmax(SCR / K21, 1.0), -1.200) * pow(0.9938, AGE) * (SEX == 1 ? 1.0 : 1.012);   // CKD-EPI 2021, mL/min/1.73 m2
double CL = TH_CL * pow(WT / WT_REF, 0.75) * pow(EGFR21 / EGFR_REF, TH_CLE);
double V1 = TH_V1 * WT / WT_REF;
double Q  = TH_Q * pow(WT / WT_REF, 0.75);
double V2 = TH_V2 * WT / WT_REF;

$TABLE
capture PRED = CENT / V1;
