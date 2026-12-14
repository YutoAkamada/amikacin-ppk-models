$PROB
Model M: Jin 2020 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 3.52 : CL, L/h
TH_CLE   : 0.229 : exponent of eGFR
EGFR_REF : 91.1 : reference eGFR
TH_V1    : 14.4 : V1, L
TH_V1W   : 0.702 : exponent of weight
WT_REF   : 51.1 : reference weight, kg
TH_Q     : 0.464 : Q, L/h
TH_V2    : 14.2 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double EGFR_MDRD = 175.0 * pow(SCR, -1.154) * pow(AGE, -0.203) * (SEX == 1 ? 1.0 : 0.742);   // mL/min/1.73 m2
double CL = TH_CL * pow(EGFR_MDRD / EGFR_REF, TH_CLE);
double V1 = TH_V1 * pow(WT / WT_REF, TH_V1W);
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
