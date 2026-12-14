$PROB
Model J: Arechiga-Alvarado 2020 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 7.1 : CL, L/h
TH_CLCG  : 0.84 : exponent of CG
CG_REF   : 130 : reference CG, mL/min
TH_V     : 20.3 : V, L
TH_VIBW  : 2.94 : exponent of IBW
IBW_REF  : 68 : reference IBW, kg
IBW_FORM : 0 : 0 = Devine IBW (main); 1 = Lorenz

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double IBW_DEVINE = (SEX == 1 ? 50.0 : 45.5) + 2.3 * (HT / 2.54 - 60.0);   // Devine, kg
double IBW_LORENZ = HT - 100.0 - (HT - 150.0) / (SEX == 1 ? 4.0 : 2.5);    // Lorenz, kg
double IBW = IBW_FORM == 1 ? IBW_LORENZ : IBW_DEVINE;
double CL = TH_CL * pow(CG / CG_REF, TH_CLCG);
double V  = TH_V * pow(IBW / IBW_REF, TH_VIBW);

$TABLE
capture PRED = CENT / V;
