$PROB
Model W: Marsot 2020 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 3.51 : CL, L/h
TH_CLE   : 0.514 : exponent of eGFR
EGFR_REF : 106 : reference eGFR (mean)
TH_V1    : 30.2 : V1, L
WT_REF   : 83.8 : reference weight (mean)
TH_Q     : 1.36 : Q, L/h
TH_V2    : 36.9 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double K09 = SEX == 1 ? 0.9 : 0.7;
double A09 = SEX == 1 ? -0.411 : -0.329;
double C09 = SEX == 1 ? 141.0 : 144.0;
double EGFR09 = C09 * pow(fmin(SCR / K09, 1.0), A09) * pow(fmax(SCR / K09, 1.0), -1.209) * pow(0.993, AGE);   // CKD-EPI 2009, mL/min/1.73 m2
double CL = TH_CL * pow(EGFR09 / EGFR_REF, TH_CLE);   // indexed value used as reported
double V1 = TH_V1 * WT / WT_REF;
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
