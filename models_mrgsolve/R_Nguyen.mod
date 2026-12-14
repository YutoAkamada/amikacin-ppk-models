$PROB
Model R: Nguyen 2026 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 3.3223 : CL, L/h
TH_CLCG  : 0.777765 : exponent of CG
CG_REF   : 62.41 : reference CG
TH_V1    : 17.0538 : V1, L
TH_V1W   : 0.921166 : exponent of ABW
ABW_REF  : 54 : reference ABW, kg
TH_Q     : 2.19082 : Q, L/h
TH_V2    : 8.83048 : V2, L
IBW_FORM : 0 : 0 = 50/45.5 + 0.9 x (height - 152) (main; formula not printed); 1 = Devine

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double IBW_DEVINE = (SEX == 1 ? 50.0 : 45.5) + 2.3 * (HT / 2.54 - 60.0);   // Devine, kg
double IBW = IBW_FORM == 1 ? IBW_DEVINE : (SEX == 1 ? 50.0 : 45.5) + 0.9 * (HT - 152.0);
double ABW = IBW + 0.4 * (WT - IBW);
double CL = TH_CL * pow(CG / CG_REF, TH_CLCG);
double V1 = TH_V1 * pow(ABW / ABW_REF, TH_V1W);
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
