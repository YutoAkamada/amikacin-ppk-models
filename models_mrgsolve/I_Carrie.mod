$PROB
Model I: Carrie 2020 (non-CRRT) (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL   : 3.02 : CL, L/h
TH_CLCG : 0.69 : exponent of CG on CL
CG_REF  : 66.7 : reference CG, mL/min
TH_V1   : 23.2 : V1, L
TH_V1CG : 0.22 : exponent of CG on V1
TH_V1W  : 0.48 : exponent of ABW on V1
ABW_REF : 79.6 : reference weight, kg
TH_Q    : 1.05 : Q, L/h
TH_V2   : 11.7 : V2, L

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double BMI = WT / pow(HT / 100.0, 2);
double IBW_LORENZ = HT - 100.0 - (HT - 150.0) / (SEX == 1 ? 4.0 : 2.5);    // Lorenz, kg
double ABW = BMI > 30 ? IBW_LORENZ + 0.43 * (WT - IBW_LORENZ) : WT;
double CL = TH_CL * pow(CG / CG_REF, TH_CLCG);
double V1 = TH_V1 * pow(CG / CG_REF, TH_V1CG) * pow(ABW / ABW_REF, TH_V1W);
double Q  = TH_Q;
double V2 = TH_V2;

$TABLE
capture PRED = CENT / V1;
