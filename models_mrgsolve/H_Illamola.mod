$PROB
Model H: Illamola 2018 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CLNR : 3.06 : non-renal CL, L/h
TH_CLR  : 1.55 : renal CL at reference CG, L/h
CG_REF  : 110 : reference CG, mL/min
TH_V1   : 14.4 : V1, L
TH_V1W  : 0.918 : exponent of weight on V1
WT_REF  : 63 : reference weight, kg
TH_Q    : 0.925 : Q, L/h
TH_V2   : 17.1 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double CL = TH_CLNR + TH_CLR * CG / CG_REF;
double V1 = TH_V1 * pow(WT / WT_REF, TH_V1W);
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
