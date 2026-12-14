$PROB
Model N: Medellin-Garibay 2022 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 2.75 : CL, L/h
TH_CLCG  : 0.7 : exponent of CG
CG_REF   : 80 : reference CG
TH_NSAID : 0.28 : fractional increase with NSAID
TH_V1    : 17.4 : V1, L
TH_V1B   : 1.16 : exponent of BMI
BMI_REF  : 25 : reference BMI
TH_Q     : 0.5 : Q, L/h
TH_V2    : 11.9 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double BMI = WT / pow(HT / 100.0, 2);
double CL = TH_CL * pow(CG / CG_REF, TH_CLCG) * (1 + TH_NSAID * NSAID);
double V1 = TH_V1 * pow(BMI / BMI_REF, TH_V1B);
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
